#!/usr/bin/env bash
# ==============================================================================
# 模块名称：GCTA 混合线性模型（MLMA）→ METAL 荟萃分析 → COJO ±1Mb 独立位点定义流水线
# 适用场景：
#   多批次/多队列复杂性状 GWAS 标准主线：
#     1) mlma        : 单批次分染色体 GCTA --mlma（GRM + PC 协变量），合并并导出
#                      METAL 标准输入表；
#     2) metal       : 基于批次清单生成并运行逆方差加权 METAL（SCHEME STDERR +
#                      AVERAGEFREQ + MINMAXFREQ + ANALYZE HETEROGENEITY）；
#     3) cojo_window : 将 GWAS/Meta 汇总转为 .ma，分染色体运行 GCTA --cojo-slct
#                      （默认 --cojo-p 1e-5），并将独立 lead SNP 两侧 ±WINDOW_BP
#                      （默认 1 Mb，1-based 闭区间）合并为无重叠基因组候选位点。
#
# 关键环境变量与参数说明：
#   - GCTA_BIN    : GCTA 可执行文件（默认 gcta64）
#   - METAL_BIN   : METAL 可执行文件（默认 metal）
#   - PYTHON_BIN  : Python3 解释器（默认 python3，用于合并与区间归并）
#   - N_CHR       : 常染色体数（默认 26 [绵羊]；牛/山羊设为 29；人设为 22）
#   - THREADS     : GCTA 线程数（默认 8）
#   - COJO_P      : COJO 条件选择阈值（默认 1e-5，用于候选区域构建，不等同全基因组显著线）
#   - WINDOW_BP   : Lead SNP 单侧扩展窗口（默认 1000000，即 ±1 Mb）
#
# 注意事项 / 常见坑点：
#   1. 坐标系统：GCTA .mlma、PLINK .bim 与输出的 genomic_loci.tsv 均为 1-based 闭区间；
#      若下游使用 BED 工具（如 bedtools），转换时须显式执行 start_0based = start - 1。
#   2. COJO 样本量 N：Meta-GWAS 若无逐变异有效样本量，需在 manifest/参数中显式指定
#      样本量口径（如各批次 N 求和或保守最大批次 N），不可静默混用。
#   3. LD 参考面板：COJO 参考面板应与目标荟萃群体的等位基因频率及 LD 结构匹配，且建议过滤 MAF >= 0.01。
# ==============================================================================
set -euo pipefail

GCTA_BIN="${GCTA_BIN:-gcta64}"
METAL_BIN="${METAL_BIN:-metal}"
PYTHON_BIN="${PYTHON_BIN:-python3}"
N_CHR="${N_CHR:-26}"
THREADS="${THREADS:-8}"
COJO_P="${COJO_P:-1e-5}"
WINDOW_BP="${WINDOW_BP:-1000000}"

if ! [[ "$N_CHR" =~ ^[1-9][0-9]*$ && "$THREADS" =~ ^[1-9][0-9]*$ && "$WINDOW_BP" =~ ^[1-9][0-9]*$ ]]; then
  echo "[ERROR] N_CHR, THREADS, and WINDOW_BP must be positive integers." >&2
  exit 1
fi

usage() {
  cat >&2 <<EOF
Usage:
  $0 mlma        <bfile_chr_template_with_%d> <grm_prefix> <pheno_file> <mpheno_idx> <qcovar_file> <out_prefix>
  $0 metal       <batch_tsv_list_file> <out_dir> <trait_prefix>
  $0 cojo_window <metal_or_mlma_file> <ref_bfile_chr_template_with_%d> <fixed_n_or_col> <out_dir> <trait_prefix>
EOF
  exit 1
}

mode="${1:-}"
[[ -n "$mode" ]] || usage
shift

if [[ "$mode" == "mlma" ]]; then
  [[ $# -eq 6 ]] || usage
  bfile_tpl="$1"
  grm_prefix="$2"
  pheno_file="$3"
  mpheno_idx="$4"
  qcovar_file="$5"
  out_prefix="$6"

  [[ -f "${grm_prefix}.grm.bin" ]] || { echo "[ERROR] GRM not found: ${grm_prefix}.grm.bin" >&2; exit 1; }
  [[ -f "$pheno_file" ]] || { echo "[ERROR] Phenotype file not found: $pheno_file" >&2; exit 1; }
  [[ -f "$qcovar_file" ]] || { echo "[ERROR] Quantitative covariate file not found: $qcovar_file" >&2; exit 1; }
  mkdir -p "$(dirname "$out_prefix")"

  chr_files=()
  for ((chr = 1; chr <= N_CHR; chr++)); do
    # shellcheck disable=SC2059
    bfile_chr="$(printf "$bfile_tpl" "$chr")"
    [[ -f "${bfile_chr}.bed" && -f "${bfile_chr}.bim" && -f "${bfile_chr}.fam" ]] || {
      echo "[ERROR] Missing PLINK files for chr${chr}: ${bfile_chr}.{bed,bim,fam}" >&2
      exit 1
    }
    chr_out="${out_prefix}.chr${chr}"
    "$GCTA_BIN" \
      --mlma \
      --bfile "$bfile_chr" \
      --grm "$grm_prefix" \
      --pheno "$pheno_file" \
      --mpheno "$mpheno_idx" \
      --qcovar "$qcovar_file" \
      --thread-num "$THREADS" \
      --out "$chr_out"
    [[ -s "${chr_out}.mlma" ]] || { echo "[ERROR] Empty MLMA output: ${chr_out}.mlma" >&2; exit 2; }
    chr_files+=("${chr_out}.mlma")
  done

  merged_mlma="${out_prefix}.merged.mlma"
  metal_tsv="${out_prefix}.metal.tsv"
  head -n 1 "${chr_files[0]}" > "$merged_mlma"
  for f in "${chr_files[@]}"; do
    tail -n +2 "$f" >> "$merged_mlma"
  done

  # Convert GCTA .mlma (Chr SNP bp A1 A2 Freq b se p) to strict METAL input schema
  awk 'BEGIN {OFS="\t"; print "Chr","MarkerName","Position","Allele1","Allele2","Freq1","Effect","StdErr","P-value"}
       NR > 1 && $8 > 0 && $9 > 0 && $9 <= 1 {
         print $1, $2, $3, $4, $5, $6, $7, $8, $9
       }' "$merged_mlma" > "$metal_tsv"

  echo "[OK] MLMA merged -> $merged_mlma | METAL input -> $metal_tsv"
  exit 0
fi

if [[ "$mode" == "metal" ]]; then
  [[ $# -eq 3 ]] || usage
  batch_list="$1"
  out_dir="$2"
  trait="$3"

  [[ -f "$batch_list" ]] || { echo "[ERROR] Batch list not found: $batch_list" >&2; exit 1; }
  mkdir -p "$out_dir"
  metal_script="${out_dir}/${trait}.metal.txt"

  {
    echo "SCHEME STDERR"
    echo "AVERAGEFREQ ON"
    echo "MINMAXFREQ ON"
    echo "SEPARATOR TAB"
    echo "MARKER   MarkerName"
    echo "ALLELE   Allele1 Allele2"
    echo "FREQ     Freq1"
    echo "EFFECT   Effect"
    echo "STDERR   StdErr"
    echo "PVAL     P-value"
    while IFS= read -r bpath; do
      [[ -z "$bpath" || "$bpath" == \#* ]] && continue
      [[ -f "$bpath" ]] || { echo "[ERROR] Missing batch METAL input: $bpath" >&2; exit 1; }
      echo "PROCESS $bpath"
    done < "$batch_list"
    echo "OUTFILE ${out_dir}/${trait}_meta_ .tbl"
    echo "ANALYZE HETEROGENEITY"
    echo "QUIT"
  } > "$metal_script"

  "$METAL_BIN" "$metal_script"
  [[ -s "${out_dir}/${trait}_meta_1.tbl" ]] || { echo "[ERROR] Expected METAL output missing: ${out_dir}/${trait}_meta_1.tbl" >&2; exit 2; }
  echo "[OK] METAL meta-analysis completed -> ${out_dir}/${trait}_meta_1.tbl"
  exit 0
fi

if [[ "$mode" == "cojo_window" ]]; then
  [[ $# -eq 5 ]] || usage
  sumstats_file="$1"
  ref_bfile_tpl="$2"
  n_spec="$3"
  out_dir="$4"
  trait="$5"

  [[ -f "$sumstats_file" ]] || { echo "[ERROR] Summary stats not found: $sumstats_file" >&2; exit 1; }
  mkdir -p "${out_dir}/per_chr"

  # Step 1: Split summary stats per chromosome into GCTA COJO .ma files + coordinate index
  "$PYTHON_BIN" - "$sumstats_file" "$n_spec" "$N_CHR" "${out_dir}/per_chr" <<'PY'
import re
import sys
from pathlib import Path
import pandas as pd

sum_path, n_spec, n_chr, out_chr_dir = Path(sys.argv[1]), sys.argv[2], int(sys.argv[3]), Path(sys.argv[4])
df = pd.read_csv(sum_path, sep=None, engine="python")
cols = set(df.columns)

if {"Chr", "SNP", "bp", "A1", "A2", "Freq", "b", "se", "p"}.issubset(cols):
    std = df.rename(columns={"Chr": "CHR", "bp": "BP", "Freq": "FREQ", "b": "BETA", "se": "SE", "p": "P"}).copy()
elif {"MarkerName", "Allele1", "Allele2", "Freq1", "Effect", "StdErr", "P-value"}.issubset(cols):
    std = df.rename(columns={
        "MarkerName": "SNP", "Allele1": "A1", "Allele2": "A2",
        "Freq1": "FREQ", "Effect": "BETA", "StdErr": "SE", "P-value": "P"
    }).copy()
    std["A1"] = std["A1"].astype(str).str.upper()
    std["A2"] = std["A2"].astype(str).str.upper()
    if {"Chr", "Position"}.issubset(cols):
        std["CHR"], std["BP"] = std["Chr"], std["Position"]
    else:
        parsed = std["SNP"].astype(str).str.extract(r"^(?:chr)?(\d+)[:_](\d+)")
        std["CHR"] = pd.to_numeric(parsed[0], errors="coerce")
        std["BP"] = pd.to_numeric(parsed[1], errors="coerce")
else:
    raise SystemExit(f"[ERROR] Unsupported summary-stats schema: {sorted(cols)}")

if n_spec.isdigit():
    std["N"] = int(n_spec)
elif n_spec in df.columns:
    std["N"] = pd.to_numeric(df[n_spec], errors="coerce")
else:
    raise SystemExit(f"[ERROR] <fixed_n_or_col>='{n_spec}' is neither a positive integer nor an existing column.")

for c in ["CHR", "BP", "FREQ", "BETA", "SE", "P", "N"]:
    std[c] = pd.to_numeric(std[c], errors="coerce")
std = std.dropna(subset=["CHR", "SNP", "BP", "A1", "A2", "FREQ", "BETA", "SE", "P", "N"])
std = std[(std["CHR"] >= 1) & (std["CHR"] <= n_chr) & (std["SE"] > 0) & (std["P"] > 0) & (std["P"] <= 1) & (std["N"] > 0)].copy()
std["CHR"] = std["CHR"].astype(int)
std["BP"] = std["BP"].astype(int)
std = std.drop_duplicates(subset=["SNP"], keep="first")
if std.empty:
    raise SystemExit("[ERROR] No valid variants left after COJO input QC.")

std[["CHR", "SNP", "BP", "A1", "A2", "FREQ", "BETA", "SE", "P", "N"]].to_csv(
    out_chr_dir / "clean_all.tsv", sep="\t", index=False
)
for chr_i, sub in std.groupby("CHR"):
    ma = sub[["SNP", "A1", "A2", "FREQ", "BETA", "SE", "P", "N"]].rename(
        columns={"FREQ": "freq", "BETA": "b", "SE": "se", "P": "p"}
    )
    ma.to_csv(out_chr_dir / f"chr{chr_i}.ma", sep="\t", index=False)
PY

  # Step 2: Run per-chromosome GCTA --cojo-slct
  for ((chr = 1; chr <= N_CHR; chr++)); do
    ma_file="${out_dir}/per_chr/chr${chr}.ma"
    [[ -s "$ma_file" ]] || continue
    # shellcheck disable=SC2059
    ref_chr="$(printf "$ref_bfile_tpl" "$chr")"
    [[ -f "${ref_chr}.bed" ]] || { echo "[ERROR] Missing COJO LD panel: ${ref_chr}.bed" >&2; exit 1; }
    "$GCTA_BIN" \
      --bfile "$ref_chr" \
      --chr "$chr" \
      --cojo-file "$ma_file" \
      --cojo-slct \
      --cojo-p "$COJO_P" \
      --thread-num "$THREADS" \
      --out "${out_dir}/per_chr/chr${chr}.cojo" || true
  done

  # Step 3: Merge independent COJO lead SNPs into +/- WINDOW_BP (1-based closed) non-overlapping genomic loci
  "$PYTHON_BIN" - "${out_dir}/per_chr" "$WINDOW_BP" "$out_dir" "$trait" <<'PY'
import sys
from pathlib import Path
import pandas as pd

chr_dir, win_bp, out_root, trait = Path(sys.argv[1]), int(sys.argv[2]), Path(sys.argv[3]), sys.argv[4]
jma_files = sorted(chr_dir.glob("chr*.cojo.jma.cojo"))
if not jma_files:
    print(f"[INFO] No COJO independent lead SNPs at threshold for {trait}.")
    pd.DataFrame(columns=["locus_id", "CHR", "start_1based", "end_1based", "lead_snp", "lead_bp", "lead_p", "n_indep_leads"]).to_csv(
        out_root / "genomic_loci.tsv", sep="\t", index=False
    )
    raise SystemExit(0)

leads = pd.concat([pd.read_csv(f, sep=r"\s+") for f in jma_files], ignore_index=True)
leads = leads.sort_values(["Chr", "bp"]).reset_index(drop=True)
leads.to_csv(out_root / "cojo_independent_snps.tsv", sep="\t", index=False)

loci = []
for chr_i, sub in leads.groupby("Chr"):
    cur_start, cur_end = None, None
    cur_rows = []
    for _, r in sub.iterrows():
        bp = int(r["bp"])
        w_s, w_e = max(1, bp - win_bp), bp + win_bp
        if cur_start is None:
            cur_start, cur_end, cur_rows = w_s, w_e, [r]
        elif w_s <= cur_end:
            cur_end = max(cur_end, w_e)
            cur_rows.append(r)
        else:
            best = min(cur_rows, key=lambda x: float(x["p"]))
            loci.append((int(chr_i), cur_start, cur_end, best["SNP"], int(best["bp"]), float(best["p"]), len(cur_rows)))
            cur_start, cur_end, cur_rows = w_s, w_e, [r]
    if cur_rows:
        best = min(cur_rows, key=lambda x: float(x["p"]))
        loci.append((int(chr_i), cur_start, cur_end, best["SNP"], int(best["bp"]), float(best["p"]), len(cur_rows)))

loci_df = pd.DataFrame(loci, columns=["CHR", "start_1based", "end_1based", "lead_snp", "lead_bp", "lead_p", "n_indep_leads"])
loci_df.insert(0, "locus_id", [f"{trait}_L{i+1:03d}" for i in range(len(loci_df))])
loci_df.to_csv(out_root / "genomic_loci.tsv", sep="\t", index=False)
print(f"[OK] {trait}: {len(leads)} COJO independent leads -> {len(loci_df)} merged +/-{win_bp}bp loci")
PY
  exit 0
fi

usage
