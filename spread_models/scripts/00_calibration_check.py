#!/usr/bin/env python3
"""Calibration checks that need no survey data. Run this first.

  1. The vector dispersal kernels reproduce the quantiles published for
     Casarin et al. (2023) and Bodino et al. (2021).
  2. The Chapman et al. (2025) model reproduces the Apulian front speed
     (5.7-7.2 km/yr) and extent from a single introduction.
  3. The White et al. (2020) within-cell progression reaches ~50% of trees
     four years after onset.

    python scripts/00_calibration_check.py
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from xfspread import chapman, config as cfg, white
from xfspread.kernels import kernel_quantiles


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--years", type=int, default=10)
    ap.add_argument("--replicates", type=int, default=3)
    ap.add_argument("--out", default="results/00_calibration.json")
    args = ap.parse_args()

    out: dict = {}

    out["casarin_short_range"] = kernel_quantiles(0.0, q=(0.5, 0.99))
    out["bodino_long_range"] = kernel_quantiles(1.0, q=(0.5, 0.98))
    print("short-range kernel (Casarin): 99% within "
          f"{out['casarin_short_range']['q99']:.0f} m  (published: 32 m)")
    print("long-range kernel (Bodino): 50% within "
          f"{out['bodino_long_range']['q50']:.0f} m, 98% within "
          f"{out['bodino_long_range']['q98']:.0f} m  (published: 200 / 400 m)")

    runs = [chapman.apulia_check(n_years=args.years, seed=s)
            for s in range(args.replicates)]
    out["chapman_apulia"] = runs
    fronts = [r["front_km_per_year"] for r in runs]
    areas = [r["area_km2"] for r in runs]
    print(f"Chapman model, {args.years} years from one introduction: "
          f"{np.median(areas):.0f} km2, front {np.median(fronts):.2f} km/yr "
          f"(published for Apulia: {cfg.APULIA_SPREAD_KM_PER_YEAR[0]}-"
          f"{cfg.APULIA_SPREAD_KM_PER_YEAR[1]} km/yr)")
    if any(r["hit_boundary"] for r in runs):
        print("  WARNING: the infection reached the edge of the test "
              "landscape; increase --extent")

    y = np.array([cfg.WHITE_LOGISTIC_SEED])
    traj = []
    for t in range(1, 8):
        y = white.logistic_growth(y)
        traj.append((t, float(y[0])))
    out["white_2020_progression"] = traj
    out["white_2020_rate"] = white.logistic_rate()
    print("White 2020 within-cell progression (infected fraction by year): "
          + ", ".join(f"{t}:{v:.2f}" for t, v in traj))
    print(f"  rate solved from the seed: r = {white.logistic_rate():.2f} /yr "
          f"(nominal plot-fit value: {cfg.WHITE_LOGISTIC_R_NOMINAL})")

    Path(args.out).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out).write_text(json.dumps(out, indent=2, default=float))
    print("written to", args.out)


if __name__ == "__main__":
    main()
