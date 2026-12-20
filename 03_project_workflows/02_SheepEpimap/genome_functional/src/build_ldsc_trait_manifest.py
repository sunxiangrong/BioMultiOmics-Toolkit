#!/usr/bin/env python3

import argparse
from pathlib import Path

import pandas as pd


def parse_args():
    parser = argparse.ArgumentParser(
        description="Build an LDSC-ready trait manifest by joining the 152-trait panel with Pan-UKB phenotype metadata."
    )
    parser.add_argument("--panel", type=Path, required=True, help="panukb_merged_trait_panel.tsv")
    parser.add_argument(
        "--phenotype-manifest",
        type=Path,
        required=True,
        help="panukb_manifest.xlsx phenotype_manifest sheet source",
    )
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--sheet-name", default="phenotype_manifest")
    return parser.parse_args()


def choose_n(row):
    if row["trait_type"] in {"continuous", "biomarkers"}:
        for key in [
            "n_cases_hq_cohort_both_sexes",
            "n_cases_full_cohort_both_sexes",
            "n_cases_EUR",
        ]:
            value = row.get(key)
            if pd.notna(value) and value:
                return int(value)
        return pd.NA

    cases = row.get("n_cases_EUR")
    controls = row.get("n_controls_EUR")
    if pd.notna(cases) and pd.notna(controls):
        return int(cases + controls)

    for key in [
        "n_cases_hq_cohort_both_sexes",
        "n_cases_full_cohort_both_sexes",
    ]:
        value = row.get(key)
        if pd.notna(value) and value:
            return int(value)

    return pd.NA


def main():
    args = parse_args()
    panel = pd.read_csv(args.panel, sep="\t")
    pheno = pd.read_excel(args.phenotype_manifest, sheet_name=args.sheet_name)

    keep_cols = [
        "filename",
        "n_cases_full_cohort_both_sexes",
        "n_cases_hq_cohort_both_sexes",
        "n_cases_EUR",
        "n_controls_EUR",
        "n_controls_AFR",
        "n_controls_AMR",
        "n_controls_CSA",
        "n_controls_EAS",
        "n_controls_MID",
        "category",
        "description",
        "description_more",
        "trait_efo_terms",
        "trait_efo_categories",
    ]
    pheno = pheno[keep_cols].copy()

    merged = panel.merge(pheno, on="filename", how="left", validate="1:1")
    merged["ldsc_N"] = merged.apply(choose_n, axis=1)
    merged["ldsc_binary_trait"] = merged["n_controls_EUR"].notna() & merged["n_cases_EUR"].notna()
    merged["ldsc_case_n"] = merged["n_cases_EUR"]
    merged["ldsc_control_n"] = merged["n_controls_EUR"]

    args.output.parent.mkdir(parents=True, exist_ok=True)
    merged.to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
