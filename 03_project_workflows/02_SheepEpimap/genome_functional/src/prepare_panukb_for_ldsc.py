#!/usr/bin/env python3

import argparse
import gzip
from pathlib import Path

import pandas as pd


def parse_args():
    parser = argparse.ArgumentParser(
        description="Convert Pan-UKB sumstats into an LDSC-friendly table with SNP, A1, A2, P, Z, N."
    )
    parser.add_argument("--input", type=Path, required=True, help="Pan-UKB .tsv.bgz file")
    parser.add_argument("--output", type=Path, required=True, help="Output .tsv.gz path")
    parser.add_argument("--n", type=float, required=True, help="Effective sample size for LDSC")
    parser.add_argument(
        "--beta-col",
        default="beta_meta_hq",
        help="Effect-size column to use",
    )
    parser.add_argument(
        "--se-col",
        default="se_meta_hq",
        help="Standard-error column to use",
    )
    parser.add_argument(
        "--neglog10p-col",
        default="neglog10_pval_meta_hq",
        help="-log10(P) column to use",
    )
    return parser.parse_args()


def main():
    args = parse_args()
    df = pd.read_csv(args.input, sep="\t", compression="gzip")

    required = {"chr", "pos", "ref", "alt", args.beta_col, args.se_col, args.neglog10p_col}
    missing = required.difference(df.columns)
    if missing:
        raise SystemExit(f"Missing required columns: {sorted(missing)}")

    out = pd.DataFrame()
    out["SNP"] = (
        "chr"
        + df["chr"].astype(str)
        + ":"
        + df["pos"].astype(str)
        + ":"
        + df["ref"].astype(str)
        + ":"
        + df["alt"].astype(str)
    )
    out["CHR"] = df["chr"].astype(str)
    out["BP"] = pd.to_numeric(df["pos"], errors="coerce").astype("Int64")
    out["A1"] = df["alt"].astype(str)
    out["A2"] = df["ref"].astype(str)
    out["P"] = 10.0 ** (-pd.to_numeric(df[args.neglog10p_col], errors="coerce"))
    beta = pd.to_numeric(df[args.beta_col], errors="coerce")
    se = pd.to_numeric(df[args.se_col], errors="coerce")
    out["Z"] = beta / se
    out["N"] = int(args.n)

    out = out.replace([float("inf"), -float("inf")], pd.NA).dropna(subset=["BP", "P", "Z"])
    out = out[(out["P"] > 0) & (out["P"] <= 1)].copy()

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(args.output, "wt") as handle:
        out.to_csv(handle, sep="\t", index=False)


if __name__ == "__main__":
    main()
