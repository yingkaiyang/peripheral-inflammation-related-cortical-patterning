#!/usr/bin/env python3

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


def export_gene_lists(pls_weights_csv: str,
                      output_dir: str,
                      z_threshold: float = 3,
                      fdr_threshold: float = 0.01):
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(pls_weights_csv)
    required = {"gene", "z_score", "p_fdr_bh"}
    missing = required.difference(df.columns)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")

    df["gene"] = df["gene"].astype(str).str.strip().str.upper()
    df["z_score"] = pd.to_numeric(df["z_score"], errors="coerce")
    df["p_fdr_bh"] = pd.to_numeric(df["p_fdr_bh"], errors="coerce")
    df = df.dropna(subset=["gene", "z_score", "p_fdr_bh"])

    pos = df.loc[(df["z_score"] > z_threshold) & (df["p_fdr_bh"] < fdr_threshold), "gene"]
    neg = df.loc[(df["z_score"] < -z_threshold) & (df["p_fdr_bh"] < fdr_threshold), "gene"]

    pos.drop_duplicates().to_csv(out / "pls1_positive_genes.txt", index=False, header=False)
    neg.drop_duplicates().to_csv(out / "pls1_negative_genes.txt", index=False, header=False)

    pd.DataFrame([{
        "z_threshold": z_threshold,
        "fdr_threshold": fdr_threshold,
        "n_positive": pos.nunique(),
        "n_negative": neg.nunique()
    }]).to_csv(out / "gene_list_summary.csv", index=False)


def parse_args():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pls-weights-csv", default="results/ahba_pls/PLS1_Comp1_gene_weights.csv")
    ap.add_argument("--output-dir", default="results/pls_gene_lists")
    ap.add_argument("--z-threshold", type=float, default=3)
    ap.add_argument("--fdr-threshold", type=float, default=0.01)
    return ap.parse_args()


if __name__ == "__main__":
    args = parse_args()
    export_gene_lists(
        pls_weights_csv=args.pls_weights_csv,
        output_dir=args.output_dir,
        z_threshold=args.z_threshold,
        fdr_threshold=args.fdr_threshold
    )
