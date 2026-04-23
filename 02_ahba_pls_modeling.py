#!/usr/bin/env python3

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import norm
from sklearn.cross_decomposition import PLSRegression
from sklearn.model_selection import KFold


def zscore(v: np.ndarray) -> np.ndarray:
    v = np.asarray(v, dtype=float)
    return (v - np.nanmean(v)) / np.nanstd(v, ddof=1)


def fdr_bh(p: np.ndarray) -> np.ndarray:
    p = np.asarray(p, dtype=float)
    order = np.argsort(p)
    ranked = p[order]
    q = ranked * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[order] = np.clip(q, 0, 1)
    return out


def orient_to_positive_y(scores: np.ndarray, weights: np.ndarray, y: np.ndarray):
    signs = np.ones(scores.shape[1])
    for k in range(scores.shape[1]):
        r = np.corrcoef(scores[:, k], y)[0, 1]
        if np.isfinite(r) and r < 0:
            signs[k] = -1
    return scores * signs, weights * signs, signs


def spin_p_value(x: np.ndarray, y: np.ndarray, spins: np.ndarray, two_sided: bool = True):
    observed = np.corrcoef(x, y)[0, 1]
    null = np.array([np.corrcoef(x, y[spins[:, i]])[0, 1] for i in range(spins.shape[1])])
    if two_sided:
        p = (1 + np.sum(np.abs(null) >= abs(observed))) / (1 + null.size)
    else:
        p = (1 + np.sum(null >= observed)) / (1 + null.size)
    return observed, p, null


def cv_prediction_correlation(X: np.ndarray, y: np.ndarray, n_components: int, n_splits: int = 10):
    folds = KFold(n_splits=min(n_splits, X.shape[0]), shuffle=True, random_state=42)
    pred = np.full(y.shape, np.nan, dtype=float)
    for train, test in folds.split(X):
        pls = PLSRegression(n_components=n_components, scale=False)
        pls.fit(X[train, :], y[train].reshape(-1, 1))
        pred[test] = pls.predict(X[test, :]).ravel()
    return float(np.corrcoef(pred, y)[0, 1])


def bootstrap_gene_weights(X: np.ndarray,
                           y: np.ndarray,
                           n_components: int,
                           n_boot: int = 5000,
                           seed: int = 2025):
    rng = np.random.default_rng(seed)
    n_roi, n_gene = X.shape
    boot = np.zeros((n_boot, n_gene), dtype=float)
    for b in range(n_boot):
        idx = rng.integers(0, n_roi, n_roi)
        pls = PLSRegression(n_components=n_components, scale=False)
        pls.fit(X[idx, :], y[idx].reshape(-1, 1))
        scores, weights, _ = orient_to_positive_y(pls.x_scores_, pls.x_weights_, y[idx])
        boot[b, :] = weights[:, 0]
    se = boot.std(axis=0, ddof=1)
    return se


def run(args):
    out_dir = Path(args.output_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    beta = pd.read_csv(args.beta_csv)
    expr = pd.read_csv(args.expression_csv, index_col=0)
    spins = np.load(args.spin_indices_npy)

    merged = beta.merge(expr, left_on=args.roi_col, right_index=True, how="inner")
    gene_names = expr.columns.to_numpy()

    y = -merged[args.beta_col].astype(float).to_numpy()
    X = merged[gene_names].astype(float).to_numpy()

    keep = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
    X = X[keep, :]
    y = y[keep]

    Xz = np.apply_along_axis(zscore, 0, X)
    yz = zscore(y)

    sweep = []
    max_k = min(args.max_components, Xz.shape[0] - 1, Xz.shape[1])
    for k in range(1, max_k + 1):
        r_cv = cv_prediction_correlation(Xz, yz, n_components=k)
        sweep.append({"n_components": k, "r_cv": r_cv, "pct_var_y_cv": 100 * r_cv * r_cv})
    pd.DataFrame(sweep).to_csv(out_dir / "component_sweep.csv", index=False)

    pls = PLSRegression(n_components=args.n_components, scale=False)
    pls.fit(Xz, yz.reshape(-1, 1))
    scores, weights, signs = orient_to_positive_y(pls.x_scores_, pls.x_weights_, yz)

    r_pls1, p_spin, null = spin_p_value(scores[:, 0], yz, spins, two_sided=True)
    np.save(out_dir / "null_r_spin_pls1.npy", null)

    se = bootstrap_gene_weights(Xz, yz, args.n_components, args.n_boot, args.seed)
    z = weights[:, 0] / se
    p_two = np.maximum(2 * norm.sf(np.abs(z)), np.finfo(float).tiny)
    q = fdr_bh(p_two)

    gene_table = pd.DataFrame({
        "gene": gene_names,
        "weight_full": weights[:, 0],
        "z_score": z,
        "p_two_sided": p_two,
        "p_fdr_bh": q,
        "abs_z": np.abs(z)
    }).sort_values("abs_z", ascending=False)
    gene_table.to_csv(out_dir / "PLS1_Comp1_gene_weights.csv", index=False)

    pd.DataFrame([{
        "n_components": args.n_components,
        "r_pls1_vs_y": r_pls1,
        "p_spin_twosided": p_spin,
        "n_spin": spins.shape[1],
        "n_boot": args.n_boot,
        "component_1_sign": signs[0]
    }]).to_csv(out_dir / "pls1_summary.csv", index=False)


def parse_args():
    ap = argparse.ArgumentParser()
    ap.add_argument("--beta-csv", default="data/roi_association_results.csv")
    ap.add_argument("--expression-csv", default="data/ahba_expression_by_roi.csv")
    ap.add_argument("--spin-indices-npy", default="data/spin_indices.npy")
    ap.add_argument("--output-dir", default="results/ahba_pls")
    ap.add_argument("--roi-col", default="roi")
    ap.add_argument("--beta-col", default="beta")
    ap.add_argument("--n-components", type=int, default=2)
    ap.add_argument("--max-components", type=int, default=20)
    ap.add_argument("--n-boot", type=int, default=5000)
    ap.add_argument("--seed", type=int, default=2025)
    return ap.parse_args()


if __name__ == "__main__":
    run(parse_args())
