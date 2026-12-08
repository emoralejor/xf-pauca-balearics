#!/usr/bin/env python3
"""Sections 2.5-2.6 / Results 3.3-3.4: ABC fit of the mixture kernel and the
date of introduction in Sencelles, plus the host-SEIR consistency check.

    python scripts/02_abc_sencelles.py --survey "45.Mostreig 15_07_2026.xlsx"
    python scripts/02_abc_sencelles.py --imperfect-detection
    python scripts/02_abc_sencelles.py --seir-check
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from xfspread import config as cfg
from xfspread.abc import run_abc
from xfspread.branching import years_to_reach_groups
from xfspread.data_io import load_survey
from xfspread.spatial import (group_summary, minimax_source,
                              single_linkage_groups, summary_statistics)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--survey", default=cfg.SURVEY_FILE)
    ap.add_argument("--island", default="Mallorca")
    ap.add_argument("--replicates", type=int, default=cfg.ABC_REPLICATES)
    ap.add_argument("--imperfect-detection", action="store_true",
                    help="60%% sensitivity and a 1-year latent period")
    ap.add_argument("--seir-check", action="store_true",
                    help="run the Gimenez-Romero host-SEIR consistency check")
    ap.add_argument("--seed", type=int, default=cfg.RANDOM_SEED)
    ap.add_argument("--outdir", default="results")
    args = ap.parse_args()

    data = load_survey(args.survey).island(args.island)
    pos, neg = data.xy("pos"), data.xy("neg")
    labels = single_linkage_groups(pos)
    groups = [g for g in group_summary(pos, labels) if g["n"] > 1]
    src, _ = minimax_source(groups)
    sample_xy = np.vstack([pos, neg])
    observed = summary_statistics(pos, neg)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    if args.seir_check:
        rows = []
        for R0, label in ((cfg.GR_R0_MEDIAN, "R0=21"), (cfg.GR_R0_MEAN, "R0=33")):
            for rep in range(8):
                rng = np.random.default_rng(args.seed + rep)
                y = years_to_reach_groups(src, groups, R=R0, p_long=1.0,
                                          rng=rng, seir=True)
                rows.append({"model": label, "R0": R0, "rep": rep,
                             "years_to_groups": y,
                             "introduction": cfg.FIRST_DETECTION_MALLORCA - y})
        df = pd.DataFrame(rows)
        print(df.groupby("model")[["years_to_groups", "introduction"]]
              .agg(["min", "median", "max"]))
        df.to_csv(outdir / "02_seir_check.csv", index=False)
        return

    tag = "imperfect" if args.imperfect_detection else "perfect"
    sens = cfg.DETECTION_SENSITIVITY if args.imperfect_detection else 1.0
    lat = cfg.DETECTION_LATENCY_YEARS if args.imperfect_detection else 0
    reps = 12 if args.imperfect_detection else args.replicates

    res = run_abc(src, groups, sample_xy, observed=observed,
                  replicates=reps, sensitivity=sens, latency_years=lat,
                  seed=args.seed,
                  progress=lambda d, t: print(f"\r  {d}/{t}", end="", flush=True))
    print()
    res.table.to_csv(outdir / f"02_abc_{tag}_all.csv", index=False)
    res.accepted.to_csv(outdir / f"02_abc_{tag}_accepted.csv", index=False)

    summary = res.date_summary()
    print(json.dumps(summary, indent=2, default=float))
    (outdir / f"02_abc_{tag}_summary.json").write_text(
        json.dumps(summary, indent=2, default=float))


if __name__ == "__main__":
    main()
