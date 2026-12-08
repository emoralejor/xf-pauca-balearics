#!/usr/bin/env python3
"""Supporting model (Section 2.8): scan of the year of introduction with the
cell-based model of White et al., under both within-cell growth curves.

    python scripts/04_white_scan.py --island Mallorca --growth 2020 \
        --years 2005 2023
    python scripts/04_white_scan.py --island Eivissa --growth 2020 \
        --years 1965 2010 --rho 0
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from xfspread import config as cfg
from xfspread import white
from xfspread.data_io import load_survey
from xfspread.likelihood import fit_q, scan_summary
from xfspread.spatial import (group_summary, minimax_source,
                              single_linkage_groups)


def land_mask_from_samples(sample_xy, cell_m=cfg.WHITE_CELL_M, pad_m=3000.0):
    x0 = np.floor((sample_xy[:, 0].min() - pad_m) / cell_m) * cell_m
    y0 = np.floor((sample_xy[:, 1].min() - pad_m) / cell_m) * cell_m
    nx = int(np.ceil((sample_xy[:, 0].max() + pad_m - x0) / cell_m))
    ny = int(np.ceil((sample_xy[:, 1].max() + pad_m - y0) / cell_m))
    mask = np.zeros((ny, nx), bool)
    j = np.clip(((sample_xy[:, 0] - x0) / cell_m).astype(int), 0, nx - 1)
    i = np.clip(((sample_xy[:, 1] - y0) / cell_m).astype(int), 0, ny - 1)
    mask[i, j] = True
    # one-cell dilation: land is where samples are, plus their neighbours
    m = mask.copy()
    m[1:, :] |= mask[:-1, :]; m[:-1, :] |= mask[1:, :]
    m[:, 1:] |= mask[:, :-1]; m[:, :-1] |= mask[:, 1:]
    return m.astype(float), x0, y0


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--survey", default=cfg.SURVEY_FILE)
    ap.add_argument("--island", default="Mallorca")
    ap.add_argument("--growth", choices=["2017", "2020"], default="2020")
    ap.add_argument("--rho", type=float, default=0.0,
                    help="long-distance release probability; "
                         "0.0035 reproduces the Apulian extent with the 2017 growth")
    ap.add_argument("--years", nargs=2, type=int, default=[2005, 2023])
    ap.add_argument("--last-survey-year", type=int, default=2026)
    ap.add_argument("--replicates", type=int, default=5)
    ap.add_argument("--seed", type=int, default=cfg.RANDOM_SEED)
    ap.add_argument("--outdir", default="results")
    args = ap.parse_args()

    data = load_survey(args.survey).island(args.island)
    df = data.df.dropna(subset=["year"])
    sample_xy = df[["x", "y"]].to_numpy(float)
    sample_year = df["year"].to_numpy(int)
    observed_pos = df["pauca"].to_numpy(bool)

    mask, x0, y0 = land_mask_from_samples(sample_xy)
    pos = data.xy("pos")
    groups = [g for g in group_summary(pos, single_linkage_groups(pos))
              if g["n"] > 1]
    src = minimax_source(groups)[0] if groups else pos.mean(axis=0)
    sj = int((src[0] - x0) / cfg.WHITE_CELL_M)
    si = int((src[1] - y0) / cfg.WHITE_CELL_M)
    print(f"land mask {mask.shape}, source cell ({si}, {sj})")

    jj = np.clip(((sample_xy[:, 0] - x0) / cfg.WHITE_CELL_M).astype(int),
                 0, mask.shape[1] - 1)
    ii = np.clip(((sample_xy[:, 1] - y0) / cfg.WHITE_CELL_M).astype(int),
                 0, mask.shape[0] - 1)

    rng_master = np.random.default_rng(args.seed)
    rows = []
    for t0 in range(args.years[0], args.years[1] + 1):
        n_years = args.last_survey_year - t0
        if n_years < 1:
            continue
        for rep in range(args.replicates):
            rng = np.random.default_rng(rng_master.integers(2 ** 63))
            states = white.simulate(mask, (si, sj), n_years, rng,
                                    growth=args.growth, rho=args.rho)
            w = np.zeros(len(sample_xy))
            for t, st in enumerate(states, start=t0 + 1):
                sel = sample_year == t
                if sel.any():
                    w[sel] = st["y"][ii[sel], jj[sel]]
            q, ll = fit_q(observed_pos, w, eps=cfg.EPS_OUTSIDE)
            rows.append({"year": t0, "rep": rep, "q": q, "loglik": ll,
                         "area_km2": white.occupied_area_km2(states[-1]["y"])})
        print(f"  {t0}: best logL "
              f"{max(r['loglik'] for r in rows if r['year'] == t0):.1f}")

    out = pd.DataFrame(rows)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    tag = f"{args.island.lower()}_{args.growth}_rho{args.rho:g}"
    out.to_csv(outdir / f"04_white_{tag}.csv", index=False)
    summary = scan_summary(out.to_dict("records"), within=cfg.LOGLIK_WITHIN)
    print(json.dumps({k: v for k, v in summary.items() if k != "profile"},
                     indent=2, default=float))
    (outdir / f"04_white_{tag}_summary.json").write_text(
        json.dumps(summary, indent=2, default=float))


if __name__ == "__main__":
    main()
