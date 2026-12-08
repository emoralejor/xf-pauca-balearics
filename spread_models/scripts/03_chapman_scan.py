#!/usr/bin/env python3
"""Main model (Section 2.3 / Results 3.2 and 3.6): scan of the year of
introduction with the Chapman et al. (2025) landscape model.

Mallorca: the source is fixed at the minimax point of Section 2.2.
Ibiza:    the source is scanned over a 4 km grid of land cells as well.

    python scripts/03_chapman_scan.py --island Mallorca --years 2008 2024
    python scripts/03_chapman_scan.py --island Eivissa  --years 1980 2016 \
        --scan-source --replicates 5
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from xfspread import chapman
from xfspread import config as cfg
from xfspread.data_io import load_survey
from xfspread.likelihood import fit_q, scan_summary
from xfspread.spatial import (group_summary, minimax_source,
                              single_linkage_groups)


def candidate_sources(land, step_m: float) -> np.ndarray:
    """Host cells on a regular grid, as candidate points of introduction."""
    ny, nx = land.shape
    k = max(1, int(round(step_m / land.cell_m)))
    ii, jj = np.mgrid[0:ny:k, 0:nx:k]
    keep = land.N[ii, jj] > 0
    x = land.x0 + (jj[keep] + 0.5) * land.cell_m
    y = land.y0 + (ii[keep] + 0.5) * land.cell_m
    return np.stack([x, y], axis=1)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--survey", default=cfg.SURVEY_FILE)
    ap.add_argument("--island", default="Mallorca")
    ap.add_argument("--years", nargs=2, type=int, default=[2008, 2024],
                    metavar=("FIRST", "LAST"))
    ap.add_argument("--last-survey-year", type=int, default=2026)
    ap.add_argument("--replicates", type=int, default=cfg.SCAN_REPLICATES)
    ap.add_argument("--scan-source", action="store_true")
    ap.add_argument("--source-step-m", type=float, default=cfg.IBIZA_SOURCE_GRID_M)
    ap.add_argument("--omega", type=float, default=cfg.OMEGA_BALEARIC)
    ap.add_argument("--seed", type=int, default=cfg.RANDOM_SEED)
    ap.add_argument("--outdir", default="results")
    args = ap.parse_args()

    data = load_survey(args.survey).island(args.island)
    df = data.df.dropna(subset=["year"])
    sample_xy = df[["x", "y"]].to_numpy(float)
    sample_year = df["year"].to_numpy(int)
    observed_pos = df["pauca"].to_numpy(bool)
    print(f"{args.island}: {len(df)} samples with a year, "
          f"{observed_pos.sum()} positives")

    land = chapman.landscape_from_samples(sample_xy, omega=args.omega)
    print(f"host landscape: {int((land.N > 0).sum())} cells of "
          f"{land.cell_m:.0f} m ({land.area_km2(land.N > 0):.0f} km2)")

    if args.scan_source:
        sources = candidate_sources(land, args.source_step_m)
    else:
        pos = data.xy("pos")
        groups = [g for g in group_summary(pos, single_linkage_groups(pos))
                  if g["n"] > 1]
        sources = minimax_source(groups)[0][None, :]
    print(f"{len(sources)} candidate source(s)")

    rng_master = np.random.default_rng(args.seed)
    rows = []
    years = range(args.years[0], args.years[1] + 1)
    for t0 in years:
        n_years = args.last_survey_year - t0
        if n_years < 1:
            continue
        for s_idx, src in enumerate(sources):
            for rep in range(args.replicates):
                rng = np.random.default_rng(rng_master.integers(2 ** 63))
                try:
                    states, params = chapman.simulate(land, src, n_years, rng,
                                                      record=True)
                except ValueError:
                    continue
                # infection weight of every sample in the year it was taken
                w = np.zeros(len(sample_xy))
                i, j = land.index_of(sample_xy)
                ok = land.inside(i, j)
                for t, st in enumerate(states, start=t0 + 1):
                    sel = ok & (sample_year == t)
                    if sel.any():
                        w[sel] = st["prevalence"][i[sel], j[sel]] > 0
                # samples taken before the introduction: not infected
                q, ll = fit_q(observed_pos, w, eps=cfg.EPS_OUTSIDE)
                rows.append({"year": t0, "source": s_idx,
                             "source_x": float(src[0]), "source_y": float(src[1]),
                             "rep": rep, "q": q, "loglik": ll,
                             "infected_km2": land.area_km2(states[-1]["infected"])})
        print(f"  {t0}: best logL "
              f"{max(r['loglik'] for r in rows if r['year'] == t0):.1f}")

    out = pd.DataFrame(rows)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    tag = args.island.lower()
    out.to_csv(outdir / f"03_chapman_{tag}.csv", index=False)

    summary = scan_summary(out.to_dict("records"), key="year",
                           within=cfg.LOGLIK_WITHIN)
    print(json.dumps({k: v for k, v in summary.items() if k != "profile"},
                     indent=2, default=float))
    (outdir / f"03_chapman_{tag}_summary.json").write_text(
        json.dumps(summary, indent=2, default=float))


if __name__ == "__main__":
    main()
