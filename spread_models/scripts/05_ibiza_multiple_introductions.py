#!/usr/bin/env python3
"""Supporting scenario (Section 2.7): several introductions of infected
planting material in Ibiza.

    python scripts/05_ibiza_multiple_introductions.py \
        --survey "45.Mostreig 15_07_2026.xlsx" --years 1980 2005
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from xfspread import config as cfg
from xfspread import multi_intro
from xfspread.data_io import load_survey
from xfspread.likelihood import fit_q, scan_summary


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--survey", default=cfg.SURVEY_FILE)
    ap.add_argument("--island", default="Eivissa")
    ap.add_argument("--n-foci", nargs="*", type=int, default=list(cfg.MULTI_N_GRID))
    ap.add_argument("--years", nargs=2, type=int, default=[1980, 2005])
    ap.add_argument("--last-survey-year", type=int, default=2026)
    ap.add_argument("--replicates", type=int, default=20)
    ap.add_argument("--seed", type=int, default=cfg.RANDOM_SEED)
    ap.add_argument("--outdir", default="results")
    args = ap.parse_args()

    data = load_survey(args.survey).island(args.island)
    df = data.df.dropna(subset=["year"])
    sample_xy = df[["x", "y"]].to_numpy(float)
    sample_year = df["year"].to_numpy(int)
    observed_pos = df["pauca"].to_numpy(bool)
    pos = data.xy("pos")

    # "land" is taken as the sampled part of the island: a jump only counts if
    # it falls within 2 km of a survey sample.
    tree = cKDTree(sample_xy)
    land_test = lambda xy: tree.query(np.atleast_2d(xy), k=1)[0] <= 2000.0

    rng_master = np.random.default_rng(args.seed)
    rows = []
    for n in args.n_foci:
        seeds = multi_intro.seed_locations(pos, n)
        for t0 in range(args.years[0], args.years[1] + 1):
            for rep in range(args.replicates):
                rng = np.random.default_rng(rng_master.integers(2 ** 63))
                states = multi_intro.simulate(
                    seeds, t0, args.last_survey_year - t0, rng, land_test)
                w = np.zeros(len(sample_xy))
                for st in states:
                    sel = sample_year == st["year"]
                    if sel.any():
                        w[sel] = multi_intro.infected_mask(
                            sample_xy[sel], st["centres"], st["radii_m"])
                q, ll = fit_q(observed_pos, w, eps=cfg.EPS_OUTSIDE)
                rows.append({"n_foci": n, "year": t0, "rep": rep,
                             "q": q, "loglik": ll})
        best = max(r["loglik"] for r in rows if r["n_foci"] == n)
        print(f"  N = {n:3d}: best logL {best:.1f}")

    out = pd.DataFrame(rows)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    out.to_csv(outdir / "05_ibiza_multi_intro.csv", index=False)

    summaries = {}
    for n, sub in out.groupby("n_foci"):
        summaries[int(n)] = scan_summary(sub.to_dict("records"),
                                         within=cfg.LOGLIK_WITHIN)
    print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk != "profile"}
                      for k, v in summaries.items()}, indent=2, default=float))
    (outdir / "05_ibiza_multi_intro_summary.json").write_text(
        json.dumps(summaries, indent=2, default=float))


if __name__ == "__main__":
    main()
