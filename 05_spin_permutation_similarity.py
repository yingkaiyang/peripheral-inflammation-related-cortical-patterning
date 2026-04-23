#!/usr/bin/env python3

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import spearmanr


def spin_corr(x: np.ndarray, y: np.ndarray, spins: np.ndarray, method: str = "pearson"):
    if method == "spearman":
        obs = spearmanr(x, y).correlation
        null = np.array([spearmanr(x, y[spins[:, i]]).correlation for i in range(spins.shape[1])])
    else:
        obs = np.corrcoef(x, y)[0, 1]
        null = np.array([np.corrcoef(x, y[spins[:, i]])[0, 1] for i in range(spins.shape[1])])
    p_two = (1 + np.sum(np.abs(null) >= abs(obs))) / (1 + null.size)
    return obs, p_two


def run(maps_csv: str,
        spin_indices_npy: str,
        output_csv: str,
        reference_map: str,
        roi_col: str = "roi",
        map_col: str = "map_id",
        value_col: str = "value"):
    maps = pd.read_csv(maps_csv)
    spins = np.load(spin_indices_npy)

    wide = maps.pivot(index=roi_col, columns=map_col, values=value_col).dropna(axis=0)
    if reference_map not in wide.columns:
        raise ValueError(f"reference_map not found: {reference_map}")

    x = wide[reference_map].to_numpy(dtype=float)
    rows = []
    for target in wide.columns:
        if target == reference_map:
            continue
        y = wide[target].to_numpy(dtype=float)
        pearson_r, pearson_p = spin_corr(x, y, spins, method="pearson")
        spearman_r, spearman_p = spin_corr(x, y, spins, method="spearman")
        rows.append({
            "reference": reference_map,
            "target": target,
            "pearson_r": pearson_r,
            "pearson_pspin_twosided": pearson_p,
            "spearman_r": spearman_r,
            "spearman_pspin_twosided": spearman_p,
            "n_perm": spins.shape[1]
        })

    out = pd.DataFrame(rows).sort_values("pearson_pspin_twosided")
    Path(output_csv).parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(output_csv, index=False)


def parse_args():
    ap = argparse.ArgumentParser()
    ap.add_argument("--maps-csv", default="data/cortical_maps_long.csv")
    ap.add_argument("--spin-indices-npy", default="data/spin_indices.npy")
    ap.add_argument("--output-csv", default="results/spin_permutation_similarity.csv")
    ap.add_argument("--reference-map", default="wbc")
    return ap.parse_args()


if __name__ == "__main__":
    args = parse_args()
    run(args.maps_csv, args.spin_indices_npy, args.output_csv, args.reference_map)
