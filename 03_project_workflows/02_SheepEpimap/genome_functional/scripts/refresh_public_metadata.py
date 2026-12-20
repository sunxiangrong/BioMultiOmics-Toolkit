#!/usr/bin/env python3

import argparse
from pathlib import Path

import pandas as pd


SUMSTATS_PLACEHOLDER = "$PANUKB_SUMSTATS_DIR"
TABIX_PLACEHOLDER = "$PANUKB_TABIX_DIR"


def parse_args():
    parser = argparse.ArgumentParser(
        description="Refresh the public-safe 152-trait metadata tables from local canonical sources."
    )
    parser.add_argument(
        "--panel",
        type=Path,
        default=Path("data/meta/panukb_merged_trait_panel.tsv"),
        help="Canonical 152-trait panel TSV to rewrite in place.",
    )
    parser.add_argument(
        "--inventory",
        type=Path,
        default=Path("data/meta/human_gwas_152_inventory.tsv"),
        help="Canonical 152-trait inventory TSV to rewrite in place.",
    )
    parser.add_argument(
        "--manifest-xlsx",
        type=Path,
        default=Path("data/meta/panukb_manifest.xlsx"),
        help="Pan-UKB metadata workbook.",
    )
    parser.add_argument(
        "--trait-map",
        type=Path,
        default=Path("data/meta/sheep_human_ultra_merged.tsv"),
        help="Local 152-trait sheep-human mapping table.",
    )
    return parser.parse_args()


def load_manifest_sheet(xlsx_path: Path, sheet_name: str) -> pd.DataFrame:
    df = pd.read_excel(xlsx_path, sheet_name=sheet_name)
    if "description" in df.columns:
        if "Description" in df.columns:
            df["Description"] = df["Description"].fillna(df["description"])
        else:
            df["Description"] = df["description"]
    if "描述" not in df.columns:
        df["描述"] = pd.NA
    if "category" in df.columns:
        if "Category" in df.columns:
            df["Category"] = df["Category"].fillna(df["category"])
        else:
            df["Category"] = df["category"]
    keep = [
        "filename",
        "trait_type",
        "Description",
        "描述",
        "Category",
        "phenocode",
        "pheno_sex",
        "coding",
        "modifier",
        "filename_tabix",
        "aws_link",
        "aws_link_tabix",
    ]
    keep = [c for c in keep if c in df.columns]
    return df[keep].drop_duplicates("filename")


def build_fill_table(manifest_xlsx: Path, trait_map_path: Path) -> pd.DataFrame:
    selected = load_manifest_sheet(manifest_xlsx, "selected")
    phenotype_manifest = load_manifest_sheet(manifest_xlsx, "phenotype_manifest")
    trait_map = pd.read_csv(trait_map_path, sep="\t")

    trait_keep = [
        "filename",
        "groups",
        "match_groups",
        "group_zh",
        "trait_type",
        "english_name",
        "chinese_name",
        "Category",
        "phenocode",
        "pheno_sex",
        "coding",
        "modifier",
        "aws_link",
    ]
    trait_keep = [c for c in trait_keep if c in trait_map.columns]
    trait_map = trait_map[trait_keep].drop_duplicates("filename")

    fill = trait_map.merge(
        selected,
        on="filename",
        how="left",
        suffixes=("", "_selected"),
    ).merge(
        phenotype_manifest,
        on="filename",
        how="left",
        suffixes=("", "_manifest"),
    )

    fill["groups_fill"] = fill.get("groups", pd.Series(index=fill.index, dtype="object")).fillna(
        fill.get("match_groups", pd.Series(index=fill.index, dtype="object"))
    )
    fill["trait_type_fill"] = (
        fill.get("trait_type", pd.Series(index=fill.index, dtype="object"))
        .fillna(fill.get("trait_type_selected", pd.Series(index=fill.index, dtype="object")))
        .fillna(fill.get("trait_type_manifest", pd.Series(index=fill.index, dtype="object")))
    )
    fill["Description_fill"] = (
        fill.get("english_name", pd.Series(index=fill.index, dtype="object"))
        .fillna(fill.get("Description", pd.Series(index=fill.index, dtype="object")))
        .fillna(fill.get("Description_selected", pd.Series(index=fill.index, dtype="object")))
        .fillna(fill.get("Description_manifest", pd.Series(index=fill.index, dtype="object")))
    )
    fill["描述_fill"] = (
        fill.get("chinese_name", pd.Series(index=fill.index, dtype="object"))
        .fillna(fill.get("描述", pd.Series(index=fill.index, dtype="object")))
        .fillna(fill.get("描述_selected", pd.Series(index=fill.index, dtype="object")))
        .fillna(fill.get("描述_manifest", pd.Series(index=fill.index, dtype="object")))
        .fillna(fill["Description_fill"])
    )
    fill["Category_fill"] = (
        fill.get("Category", pd.Series(index=fill.index, dtype="object"))
        .fillna(fill.get("Category_selected", pd.Series(index=fill.index, dtype="object")))
        .fillna(fill.get("Category_manifest", pd.Series(index=fill.index, dtype="object")))
    )
    fill["phenocode_fill"] = (
        fill.get("phenocode", pd.Series(index=fill.index, dtype="object"))
        .fillna(fill.get("phenocode_selected", pd.Series(index=fill.index, dtype="object")))
        .fillna(fill.get("phenocode_manifest", pd.Series(index=fill.index, dtype="object")))
    )
    fill["pheno_sex_fill"] = (
        fill.get("pheno_sex", pd.Series(index=fill.index, dtype="object"))
        .fillna(fill.get("pheno_sex_selected", pd.Series(index=fill.index, dtype="object")))
        .fillna(fill.get("pheno_sex_manifest", pd.Series(index=fill.index, dtype="object")))
    )
    fill["coding_fill"] = (
        fill.get("coding", pd.Series(index=fill.index, dtype="object"))
        .fillna(fill.get("coding_selected", pd.Series(index=fill.index, dtype="object")))
        .fillna(fill.get("coding_manifest", pd.Series(index=fill.index, dtype="object")))
    )
    fill["modifier_fill"] = (
        fill.get("modifier", pd.Series(index=fill.index, dtype="object"))
        .fillna(fill.get("modifier_selected", pd.Series(index=fill.index, dtype="object")))
        .fillna(fill.get("modifier_manifest", pd.Series(index=fill.index, dtype="object")))
    )
    fill["filename_tabix_fill"] = (
        fill.get("filename_tabix", pd.Series(index=fill.index, dtype="object"))
        .fillna(fill.get("filename_tabix_selected", pd.Series(index=fill.index, dtype="object")))
        .fillna(fill.get("filename_tabix_manifest", pd.Series(index=fill.index, dtype="object")))
    )
    fill["aws_link_fill"] = (
        fill.get("aws_link", pd.Series(index=fill.index, dtype="object"))
        .fillna(fill.get("aws_link_selected", pd.Series(index=fill.index, dtype="object")))
        .fillna(fill.get("aws_link_manifest", pd.Series(index=fill.index, dtype="object")))
    )
    fill["aws_link_tabix_fill"] = (
        fill.get("aws_link_tabix", pd.Series(index=fill.index, dtype="object"))
        .fillna(fill.get("aws_link_tabix_selected", pd.Series(index=fill.index, dtype="object")))
        .fillna(fill.get("aws_link_tabix_manifest", pd.Series(index=fill.index, dtype="object")))
    )

    keep_cols = [
        "filename",
        "groups_fill",
        "trait_type_fill",
        "Description_fill",
        "描述_fill",
        "Category_fill",
        "phenocode_fill",
        "pheno_sex_fill",
        "coding_fill",
        "modifier_fill",
        "filename_tabix_fill",
        "aws_link_fill",
        "aws_link_tabix_fill",
    ]
    return fill[keep_cols].drop_duplicates("filename")


def refresh_panel(panel_path: Path, fill: pd.DataFrame):
    df = pd.read_csv(panel_path, sep="\t")
    merged = df.merge(fill, on="filename", how="left", validate="1:1")
    replacements = {
        "groups": "groups_fill",
        "trait_type": "trait_type_fill",
        "Description": "Description_fill",
        "描述": "描述_fill",
        "Category": "Category_fill",
        "phenocode": "phenocode_fill",
        "pheno_sex": "pheno_sex_fill",
        "coding": "coding_fill",
        "modifier": "modifier_fill",
        "filename_tabix": "filename_tabix_fill",
        "aws_link": "aws_link_fill",
        "aws_link_tabix": "aws_link_tabix_fill",
    }
    for target, src in replacements.items():
        merged[target] = merged[target].fillna(merged[src])
    merged = merged[df.columns]
    merged.to_csv(panel_path, sep="\t", index=False)


def refresh_inventory(inventory_path: Path, fill: pd.DataFrame):
    df = pd.read_csv(inventory_path, sep="\t")
    merged = df.merge(fill, on="filename", how="left", validate="1:1")
    replacements = {
        "groups": "groups_fill",
        "trait_type": "trait_type_fill",
        "Description": "Description_fill",
        "描述": "描述_fill",
        "phenocode": "phenocode_fill",
        "filename_tabix": "filename_tabix_fill",
        "aws_link": "aws_link_fill",
        "aws_link_tabix": "aws_link_tabix_fill",
    }
    for target, src in replacements.items():
        merged[target] = merged[target].fillna(merged[src])

    merged["sumstats_path"] = merged["filename"].map(lambda x: f"{SUMSTATS_PLACEHOLDER}/{x}")
    merged["tabix_path"] = merged["filename_tabix"].map(lambda x: f"{TABIX_PLACEHOLDER}/{x}")
    merged = merged[df.columns]
    merged.to_csv(inventory_path, sep="\t", index=False)


def main():
    args = parse_args()
    fill = build_fill_table(args.manifest_xlsx, args.trait_map)
    refresh_panel(args.panel, fill)
    refresh_inventory(args.inventory, fill)


if __name__ == "__main__":
    main()
