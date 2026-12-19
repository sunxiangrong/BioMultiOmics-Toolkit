#!/usr/bin/env bash
# ==============================================================================
# 【脚本名称】01_wgs_gatk4_gvcf_and_joint_calling.sh
# 【功能定位】服务器端全基因组重测序（WGS）单样本预处理、gVCF 变异检测与队列联合分型标准模板
# 【原始来源】整理自 <project:ias-wgs>/scripts/ 及 bio-scripts/PIPELINES/wgs-snakemake-20240109/
#
# 【关键参数（全部通过环境变量或命令行覆盖，严禁硬编码服务器路径）】
#   REF_FASTA     : 参考基因组 FASTA（如山羊 ARS1 / 绵羊 Oar_rambouillet_v1.0 / 牛 ARS-UCD1.2，需提前建立 .fai/.dict/bwa 索引）
#   SAMPLE_ID     : 样本编号
#   FQ_R1 / FQ_R2 : 双端原始测序 FASTQ（.fq.gz）
#   CHROM         : 目标染色体名称（用于分染色体并行 HaplotypeCaller，减少单任务耗时）
#   OUT_DIR       : 输出根目录（自动创建 clean_fq/ bam/ gvcf/ logs/）
#   THREADS       : CPU 线程数（默认 8）
#   JAVA_MEM_GB   : GATK Java 堆内存上限 GB（默认 16）
#
# 【注意事项 / 踩坑提示】
#   1. 坐标系规范：VCF/gVCF 为 1-based closed；BED 区间文件为 0-based half-open，切勿混用。
#   2. 断点续跑与原子哨兵：每一步完成后写入 .done 哨兵文件，重试前先检查输出非空与索引存在。
#   3. 集群调度适配：本脚本为单样本/单染色体执行单元，外层可直接由 SLURM (sbatch --array) 或 LSF/jsub 调用。
#   4. 大队列 Joint Genotyping：样本数 > 100 时优先使用 GenomicsDBImport 分染色体导入，避免 CombineGVCFs 内存爆炸。
# ==============================================================================

set -euo pipefail

# --- Parse required arguments / Validate environment ---
if [ "$#" -lt 5 ]; then
  echo "Usage: $0 <SAMPLE_ID> <FQ_R1> <FQ_R2> <CHROM> <OUT_DIR>" >&2
  echo "Required env: REF_FASTA (optional: THREADS=8, JAVA_MEM_GB=16, GATK_BIN=gatk)" >&2
  exit 2
fi

SAMPLE_ID="$1"
FQ_R1="$2"
FQ_R2="$3"
CHROM="$4"
OUT_DIR="$5"

: "${REF_FASTA:?ERROR: Please export REF_FASTA=/path/to/reference.fa}"
THREADS="${THREADS:-8}"
JAVA_MEM_GB="${JAVA_MEM_GB:-16}"
GATK_BIN="${GATK_BIN:-gatk}"

# Verify required input files and reference indexes before allocating compute
for f in "$REF_FASTA" "${REF_FASTA}.fai" "$FQ_R1" "$FQ_R2"; do
  if [ ! -s "$f" ]; then
    echo "ERROR: Missing or empty required file: $f" >&2
    exit 3
  fi
done

mkdir -p "$OUT_DIR"/{clean_fq,bam,gvcf,logs}

# --- Step 1: Adapter trimming and read QC with fastp ---
CLEAN_R1="$OUT_DIR/clean_fq/${SAMPLE_ID}.clean.R1.fq.gz"
CLEAN_R2="$OUT_DIR/clean_fq/${SAMPLE_ID}.clean.R2.fq.gz"
FASTP_DONE="$OUT_DIR/clean_fq/${SAMPLE_ID}.fastp.done"

if [ ! -f "$FASTP_DONE" ]; then
  fastp \
    -i "$FQ_R1" -I "$FQ_R2" \
    -o "$CLEAN_R1" -O "$CLEAN_R2" \
    --thread "$THREADS" \
    --json "$OUT_DIR/logs/${SAMPLE_ID}.fastp.json" \
    --html "$OUT_DIR/logs/${SAMPLE_ID}.fastp.html" \
    > "$OUT_DIR/logs/${SAMPLE_ID}.fastp.log" 2>&1
  touch "$FASTP_DONE"
fi

# --- Step 2: BWA-MEM alignment, coordinate sorting, and duplicate marking ---
DEDUP_BAM="$OUT_DIR/bam/${SAMPLE_ID}.dedup.bam"
BAM_DONE="$OUT_DIR/bam/${SAMPLE_ID}.bam.done"

if [ ! -f "$BAM_DONE" ]; then
  SORTED_BAM="$OUT_DIR/bam/${SAMPLE_ID}.sorted.bam"
  RG="@RG\tID:${SAMPLE_ID}\tSM:${SAMPLE_ID}\tPL:ILLUMINA"

  # Stream BWA-MEM directly into samtools sort to avoid large uncompressed SAM files
  bwa mem -t "$THREADS" -M -R "$RG" "$REF_FASTA" "$CLEAN_R1" "$CLEAN_R2" \
    2> "$OUT_DIR/logs/${SAMPLE_ID}.bwa.log" \
    | samtools sort -@ "$THREADS" -o "$SORTED_BAM" -

  "$GATK_BIN" --java-options "-Xmx${JAVA_MEM_GB}g" MarkDuplicates \
    -I "$SORTED_BAM" \
    -O "$DEDUP_BAM" \
    -M "$OUT_DIR/logs/${SAMPLE_ID}.markdup.metrics.txt" \
    --CREATE_INDEX true \
    > "$OUT_DIR/logs/${SAMPLE_ID}.markdup.log" 2>&1

  # Remove intermediate sorted BAM only after both dedup BAM and its index are verified
  DEDUP_BAI="${DEDUP_BAM%.bam}.bai"
  if [ -s "$DEDUP_BAM" ] && { [ -s "${DEDUP_BAM}.bai" ] || [ -s "$DEDUP_BAI" ]; }; then
    rm -f "$SORTED_BAM"
    touch "$BAM_DONE"
  else
    echo "ERROR: Dedup BAM or BAM index missing for ${SAMPLE_ID}" >&2
    exit 4
  fi
fi

# --- Step 3: Per-chromosome GATK4 HaplotypeCaller in GVCF mode ---
GVCF_OUT="$OUT_DIR/gvcf/${SAMPLE_ID}.${CHROM}.g.vcf.gz"
HC_DONE="$OUT_DIR/gvcf/${SAMPLE_ID}.${CHROM}.hc.done"

if [ ! -f "$HC_DONE" ]; then
  "$GATK_BIN" --java-options "-Xmx${JAVA_MEM_GB}g" HaplotypeCaller \
    -R "$REF_FASTA" \
    -I "$DEDUP_BAM" \
    -L "$CHROM" \
    -O "$GVCF_OUT" \
    -ERC GVCF \
    --native-pair-hmm-threads "$THREADS" \
    > "$OUT_DIR/logs/${SAMPLE_ID}.${CHROM}.hc.log" 2>&1

  # Ensure tabix index exists explicitly before creating sentinel
  if [ -s "$GVCF_OUT" ] && [ ! -s "${GVCF_OUT}.tbi" ]; then
    "$GATK_BIN" IndexFeatureFile -I "$GVCF_OUT" >> "$OUT_DIR/logs/${SAMPLE_ID}.${CHROM}.hc.log" 2>&1 \
      || tabix -p vcf "$GVCF_OUT"
  fi

  # Guard sentinel creation on non-empty gVCF and tabix index
  if [ -s "$GVCF_OUT" ] && [ -s "${GVCF_OUT}.tbi" ]; then
    touch "$HC_DONE"
  else
    echo "ERROR: HaplotypeCaller output incomplete for ${SAMPLE_ID} ${CHROM}" >&2
    exit 4
  fi
fi

echo "[OK] Completed WGS preprocessing and gVCF calling for ${SAMPLE_ID} (${CHROM})."
