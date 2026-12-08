"""Spatial structure of an outbreak: groups, gaps and the minimax source
(Section 2.2 of the supplementary text).
"""
from __future__ import annotations

import numpy as np
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.sparse.csgraph import minimum_spanning_tree
from scipy.spatial import cKDTree
from scipy.spatial.distance import pdist, squareform

from . import config as cfg


def single_linkage_groups(xy: np.ndarray,
                          threshold_m: float = cfg.CLUSTER_THRESHOLD_M) -> np.ndarray:
    """Group points so that every step within a group is <= threshold_m."""
    if len(xy) < 2:
        return np.ones(len(xy), dtype=int)
    Z = linkage(xy, method="single")
    return fcluster(Z, t=threshold_m, criterion="distance")


def mst_gaps(xy: np.ndarray, threshold_m: float = cfg.CLUSTER_THRESHOLD_M):
    """Edges of the minimum spanning tree longer than threshold_m.

    Returns (lengths, pairs) sorted by increasing length; these are the gaps
    separating the groups.
    """
    D = squareform(pdist(xy))
    mst = minimum_spanning_tree(D).tocoo()
    keep = mst.data > threshold_m
    lengths = mst.data[keep]
    pairs = np.stack([mst.row[keep], mst.col[keep]], axis=1)
    order = np.argsort(lengths)
    return lengths[order], pairs[order]


def group_summary(xy: np.ndarray, labels: np.ndarray) -> list[dict]:
    out = []
    for lab in np.unique(labels):
        pts = xy[labels == lab]
        out.append({
            "group": int(lab),
            "n": int(len(pts)),
            "centroid": pts.mean(axis=0),
            "points": pts,
        })
    return sorted(out, key=lambda g: -g["n"])


def minimax_source(groups: list[dict],
                   grid_m: float = cfg.MINIMAX_GRID_M,
                   pad_m: float = 1500.0):
    """Point minimising the maximum distance to the nearest positive of each
    group (minimax criterion), searched on a regular grid.

    Returns (source_xy, max_distance_m).
    """
    allpts = np.vstack([g["points"] for g in groups])
    x0, y0 = allpts.min(axis=0) - pad_m
    x1, y1 = allpts.max(axis=0) + pad_m
    gx = np.arange(x0, x1 + grid_m, grid_m)
    gy = np.arange(y0, y1 + grid_m, grid_m)
    GX, GY = np.meshgrid(gx, gy)
    grid = np.stack([GX.ravel(), GY.ravel()], axis=1)

    worst = np.zeros(len(grid))
    for g in groups:
        tree = cKDTree(g["points"])
        d, _ = tree.query(grid, k=1)
        worst = np.maximum(worst, d)

    i = int(np.argmin(worst))
    return grid[i], float(worst[i])


def summary_statistics(pos_xy: np.ndarray,
                       neg_xy: np.ndarray,
                       cell_m: float = cfg.SUMMARY_CELL_M,
                       ring_km: tuple = cfg.OUTER_RING_KM) -> dict:
    """The four observed summary statistics used by the ABC (Section 2.5)."""
    tree_pos = cKDTree(pos_xy)
    all_xy = np.vstack([pos_xy, neg_xy])
    is_pos = np.r_[np.ones(len(pos_xy), bool), np.zeros(len(neg_xy), bool)]

    d_pos, _ = tree_pos.query(all_xy, k=1)

    near = d_pos <= 500.0
    prev_500 = float(is_pos[near].mean()) if near.any() else np.nan

    cells = np.floor(all_xy[near] / cell_m).astype(np.int64)
    keys = cells[:, 0] * 10_000_000 + cells[:, 1]
    frac_pos_cells, mean_prev = np.nan, np.nan
    if len(keys):
        uniq, inv = np.unique(keys, return_inverse=True)
        n_cell = np.bincount(inv, minlength=len(uniq))
        k_cell = np.bincount(inv, weights=is_pos[near].astype(float),
                             minlength=len(uniq))
        frac_pos_cells = float((k_cell > 0).mean())
        with np.errstate(invalid="ignore"):
            prev = k_cell[k_cell > 0] / n_cell[k_cell > 0]
        mean_prev = float(prev.mean()) if len(prev) else np.nan

    ring = (d_pos > ring_km[0] * 1000.0) & (d_pos <= ring_km[1] * 1000.0)
    n_out = int(is_pos[ring].sum())

    return {
        "prev_within_500m": prev_500,
        "frac_cells_positive": frac_pos_cells,
        "mean_prev_in_positive_cells": mean_prev,
        "positives_0_5_to_5km": n_out,
        "n_samples_within_500m": int(near.sum()),
        "n_samples_in_ring": int(ring.sum()),
    }
