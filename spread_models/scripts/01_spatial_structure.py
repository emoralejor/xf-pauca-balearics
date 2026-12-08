#!/usr/bin/env python3
"""Section 2.2 / Results 3.1: spatial structure of the Sencelles outbreak.

Groups the ST53 positives, measures the gaps between groups, locates the
minimax source and recomputes the four observed summary statistics used by the
ABC.

    python scripts/01_spatial_structure.py --survey "45.Mostreig 15_07_2026.xlsx"
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from xfspread import config as cfg
from xfspread.data_io import load_survey
from xfspread.spatial import (group_summary, minimax_source, mst_gaps,
                              single_linkage_groups, summary_statistics)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--survey", default=cfg.SURVEY_FILE)
    ap.add_argument("--island", default="Mallorca")
    ap.add_argument("--out", default="results/01_spatial_structure.json")
    ap.add_argument("--threshold", type=float, default=cfg.CLUSTER_THRESHOLD_M)
    args = ap.parse_args()

    data = load_survey(args.survey).island(args.island)
    pos = data.xy("pos")
    neg = data.xy("neg")
    print(f"{args.island}: {len(data.df)} samples, {len(pos)} pauca positives, "
          f"{len(neg)} negatives")

    labels = single_linkage_groups(pos, args.threshold)
    groups = group_summary(pos, labels)
    print("group sizes:", [g["n"] for g in groups])

    gaps, _ = mst_gaps(pos, args.threshold)
    print("gaps > %.0f m:" % args.threshold, np.round(gaps).astype(int).tolist())

    main_groups = [g for g in groups if g["n"] > 1] if cfg.ISOLATED_POSITIVE_EXCLUDED \
        else groups
    src, worst = minimax_source(main_groups)
    print(f"minimax source: X {src[0]:.0f}  Y {src[1]:.0f}  "
          f"(max distance to a group: {worst:.0f} m)")

    stats = summary_statistics(pos, neg)
    print("observed summary statistics:")
    for k, v in stats.items():
        print(f"  {k}: {v}")

    out = {
        "island": args.island,
        "n_samples": int(len(data.df)),
        "n_positives": int(len(pos)),
        "group_sizes": [int(g["n"]) for g in groups],
        "gaps_m": [float(g) for g in gaps],
        "source_xy": [float(src[0]), float(src[1])],
        "source_max_distance_m": worst,
        "summary_statistics": {k: (float(v) if v == v else None)
                               for k, v in stats.items()},
    }
    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps(out, indent=2))
    print("written to", args.out)


if __name__ == "__main__":
    main()
