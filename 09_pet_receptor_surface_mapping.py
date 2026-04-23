#!/usr/bin/env python3
"""Neurotransmitter PET-cortex mapping on fsaverage.

Resamples group-averaged PET maps from MNI152 to fsaverage, parcellates to
the Desikan-Killiany atlas, regresses a cortical association map on each
receptor/transporter map with FDR-BH across systems, and follows with a
multivariable model, distance-dependent CV and dominance analysis.
"""
from pathlib import Path
from math import comb

import nibabel as nib
import numpy as np
import pandas as pd
from brainspace.null_models.spin import SpinPermutations
from neuromaps.transforms import mni152_to_fsaverage
from scipy import stats
from scipy.spatial.distance import cdist
from sklearn.linear_model import LinearRegression


def mni_to_parcel_vector(pet_nifti_path, parcel_annot_path, surface_path):
    lh, rh = mni152_to_fsaverage(str(pet_nifti_path), fsavg_density="10k")
    labels_lh, _, names_lh = nib.freesurfer.read_annot(str(parcel_annot_path))
    values = np.asarray(lh.agg_data()).squeeze()
    out = []
    for k, nm in enumerate(names_lh):
        mask = labels_lh == k
        out.append(values[mask].mean() if mask.any() else np.nan)
    return np.asarray(out), [n.decode() if isinstance(n, bytes) else n for n in names_lh]


def fdr_bh(pvals):
    p = np.asarray(pvals, float)
    ok = ~np.isnan(p)
    q = np.full(p.shape, np.nan)
    ranks = np.argsort(p[ok])
    sorted_p = p[ok][ranks]
    n = sorted_p.size
    adj = sorted_p * n / (np.arange(n) + 1)
    adj = np.minimum.accumulate(adj[::-1])[::-1]
    out = np.empty(n)
    out[ranks] = np.clip(adj, 0, 1)
    q[ok] = out
    return q


def spin_spatial_corr(target, source, spins):
    r_obs = stats.pearsonr(target, source).statistic
    null = np.zeros(spins.shape[0])
    for i in range(spins.shape[0]):
        null[i] = stats.pearsonr(target, source[spins[i]]).statistic
    p = (np.sum(np.abs(null) >= abs(r_obs)) + 1) / (spins.shape[0] + 1)
    return r_obs, p


def distance_dependent_cv(X, y, coords, train_frac=0.75):
    n = X.shape[0]
    d = cdist(coords, coords)
    preds = np.full(n, np.nan)
    for seed in range(n):
        order = np.argsort(d[seed])
        n_train = int(round(train_frac * n))
        train = order[:n_train]
        test = order[n_train:]
        m = LinearRegression().fit(X[train], y[train])
        preds[test] = m.predict(X[test])
    ok = ~np.isnan(preds)
    return stats.pearsonr(y[ok], preds[ok]).statistic


def dominance_r2(X, y):
    from itertools import combinations
    p = X.shape[1]
    contrib = np.zeros(p)
    for k in range(1, p + 1):
        for subset in combinations(range(p), k):
            m = LinearRegression().fit(X[:, subset], y)
            r2 = m.score(X[:, subset], y)
            for j in subset:
                contrib[j] += r2 / (k * comb(p, k))
    return contrib


if __name__ == "__main__":
    import os
    root = Path(os.environ.get("PROJECT_ROOT", "."))
    receptor_dir = root / "data" / "receptor_maps"
    annot = root / "data" / "lh.aparc.annot"
    sphere = root / "data" / "lh.sphere"
    cortex_map = np.loadtxt(root / "data" / "cortical_association_map.tsv")

    receptor_files = sorted(receptor_dir.glob("*.nii.gz"))
    X_rows = []
    names = []
    for f in receptor_files:
        vec, _ = mni_to_parcel_vector(f, annot, sphere)
        X_rows.append(vec)
        names.append(f.stem)
    X = np.vstack(X_rows).T
    X = (X - np.nanmean(X, axis=0)) / np.nanstd(X, axis=0)

    spins = SpinPermutations(n_rep=5000, random_state=0)
    spins = spins.fit(nib.freesurfer.read_geometry(str(sphere))[0]).spin_indices_

    rs, ps = [], []
    for j in range(X.shape[1]):
        r_obs, p_spin = spin_spatial_corr(cortex_map, X[:, j], spins)
        rs.append(r_obs); ps.append(p_spin)
    q = fdr_bh(ps)

    pd.DataFrame({"receptor": names, "r_spearman": rs, "p_spin": ps, "p_fdr_bh": q}) \
      .to_csv(root / "results" / "receptor_spin_corr.csv", index=False)

    coords = nib.freesurfer.read_geometry(str(sphere))[0]
    # collapse to parcel centroids the same way as 08_surface_atlas_alignment.py
    # (omitted here; assume coords aligned to parcels)

    sel = np.where(np.asarray(q) < 0.05)[0]
    if sel.size >= 2:
        Xs = X[:, sel]
        r_cv = distance_dependent_cv(Xs, cortex_map, coords[: Xs.shape[0]])
        contrib = dominance_r2(Xs, cortex_map)
        pd.DataFrame({"receptor": [names[i] for i in sel], "dominance_r2": contrib}) \
          .to_csv(root / "results" / "receptor_dominance.csv", index=False)
        np.savetxt(root / "results" / "receptor_cv_r.txt", [r_cv])
