#!/usr/bin/env python3
"""FreeSurfer surface atlas parsing and region centroid extraction.

Reads an lh/rh .annot file, returns parcel labels and per-parcel vertex
centroids on the spherical surface, and builds a parcel-by-parcel geodesic
approximation using Euclidean distance between centroids (adequate for
correlation/spin analyses but not a true geodesic).
"""
from pathlib import Path

import nibabel as nib
import numpy as np

try:
    from rapidfuzz import process as fuzz_process
except ImportError:  # pragma: no cover
    import difflib

    class fuzz_process:  # type: ignore
        @staticmethod
        def extractOne(query, choices, score_cutoff=None):
            match = difflib.get_close_matches(query, choices, n=1)
            if match:
                return (match[0], 100, 0)
            return None


def load_annot(annot_path):
    labels, ctab, names = nib.freesurfer.read_annot(str(annot_path))
    names = [n.decode() if isinstance(n, bytes) else n for n in names]
    return labels, ctab, names


def parcel_centroids(surface_path, labels, names, drop_labels=("unknown", "corpuscallosum")):
    coords, _ = nib.freesurfer.read_geometry(str(surface_path))
    keep = [n not in drop_labels for n in names]
    centroids = {}
    for k, name in enumerate(names):
        if not keep[k]:
            continue
        mask = labels == k
        if mask.sum() == 0:
            continue
        centroids[name] = coords[mask].mean(axis=0)
    return centroids


def parcel_distance_matrix(centroids):
    keys = list(centroids)
    mat = np.zeros((len(keys), len(keys)))
    arr = np.stack([centroids[k] for k in keys])
    for i, a in enumerate(arr):
        mat[i] = np.linalg.norm(arr - a, axis=1)
    return keys, mat


def match_parcel_labels(query_labels, atlas_labels, cutoff=70):
    mapping = {}
    for q in query_labels:
        hit = fuzz_process.extractOne(q, atlas_labels, score_cutoff=cutoff)
        mapping[q] = hit[0] if hit else None
    return mapping


if __name__ == "__main__":
    import os
    root = Path(os.environ.get("PROJECT_ROOT", "."))
    lh_labels, _, lh_names = load_annot(root / "data" / "lh.aparc.annot")
    centroids = parcel_centroids(root / "data" / "lh.sphere", lh_labels, lh_names)
    keys, dmat = parcel_distance_matrix(centroids)
    np.savetxt(root / "results" / "parcel_centroid_distance.tsv", dmat,
               delimiter="\t", header="\t".join(keys), comments="")
