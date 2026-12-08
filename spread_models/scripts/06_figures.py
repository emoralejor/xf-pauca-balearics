#!/usr/bin/env python3
"""Figures 1-4 of the supplementary text.

    python scripts/06_figures.py --survey "45.Mostreig 15_07_2026.xlsx" \
        --figures 1 2 3 4
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from xfspread import config as cfg
from xfspread.data_io import load_survey
from xfspread.spatial import (group_summary, minimax_source, mst_gaps,
                              single_linkage_groups)

plt.rcParams.update({
    "font.size": 8, "axes.labelsize": 8, "axes.titlesize": 9,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
    "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 300, "savefig.bbox": "tight",
})

MAIN = "#c0392b"      # main model (Chapman et al. 2025)
SUPPORT = "#2c6fbb"   # supporting models


def figure1(data, outdir: Path) -> None:
    """Groups, gaps and inferred source of the Sencelles outbreak."""
    pos, neg = data.xy("pos"), data.xy("neg")
    labels = single_linkage_groups(pos)
    groups = group_summary(pos, labels)
    main_groups = [g for g in groups if g["n"] > 1]
    src, worst = minimax_source(main_groups)
    gaps, pairs = mst_gaps(pos)

    fig, ax = plt.subplots(figsize=(5.2, 4.0))
    sel = np.linalg.norm(neg - src, axis=1) < 3000
    ax.scatter(neg[sel, 0], neg[sel, 1], s=3, c="0.75", lw=0, label="negative")
    colours = plt.cm.tab10(np.linspace(0, 1, 10))
    for k, g in enumerate(groups):
        ax.scatter(g["points"][:, 0], g["points"][:, 1], s=12,
                   color=colours[k % 10], lw=0, label=f"group {k+1} (n={g['n']})")
    for (i, j), d in zip(pairs, gaps):
        ax.plot(pos[[i, j], 0], pos[[i, j], 1], ls="--", lw=0.6, c="0.4")
    ax.scatter(*src, marker="*", s=160, c="k", zorder=5, label="inferred source")
    circ = plt.Circle(src, worst, fill=False, ls=":", lw=0.8, ec="k")
    ax.add_patch(circ)
    ax.set_aspect("equal")
    ax.set_xlabel("UTM X (m)"); ax.set_ylabel("UTM Y (m)")
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False)
    fig.savefig(outdir / "figure1_outbreak_structure.png")
    plt.close(fig)


def figure2(results_dir: Path, outdir: Path) -> None:
    """ABC fit: distance by p, and the year of introduction in the accepted set."""
    files = {
        "perfect detection": results_dir / "02_abc_perfect_all.csv",
        "60% sensitivity, 1-yr latency": results_dir / "02_abc_imperfect_all.csv",
    }
    have = {k: pd.read_csv(v) for k, v in files.items() if v.exists()}
    if not have:
        print("figure 2 skipped: run scripts/02_abc_sencelles.py first")
        return

    fig, axes = plt.subplots(1, 2, figsize=(6.6, 2.8))
    df = next(iter(have.values()))
    ok = np.isfinite(df["distance"])
    axes[0].scatter(df.loc[ok, "p"] + 1e-4, df.loc[ok, "distance"],
                    s=8, c=SUPPORT, alpha=0.4, lw=0)
    med = df[ok].groupby("p")["distance"].median()
    axes[0].plot(med.index + 1e-4, med.values, c=MAIN, lw=1.2)
    axes[0].set_xscale("log"); axes[0].set_yscale("log")
    axes[0].set_xlabel("proportion of long-range transmissions, $p$")
    axes[0].set_ylabel("distance to observed statistics")

    for k, (label, d) in enumerate(have.items()):
        n_acc = max(1, int(round(cfg.ABC_ACCEPT_FRACTION
                                 * np.isfinite(d["distance"]).sum())))
        acc = d[np.isfinite(d["distance"])].nsmallest(n_acc, "distance")
        yrs = cfg.FIRST_DETECTION_MALLORCA - acc["years_to_fit"]
        axes[1].hist(yrs, bins=np.arange(2005, 2026) - 0.5, alpha=0.6,
                     label=label, color=[MAIN, SUPPORT][k])
    axes[1].set_xlabel("estimated year of introduction")
    axes[1].set_ylabel("accepted simulations")
    axes[1].legend(frameon=False)
    fig.savefig(outdir / "figure2_abc_fit.png")
    plt.close(fig)


def figure3(data, outdir: Path) -> None:
    """Ibiza positives by year of first detection."""
    df = data.df.dropna(subset=["year"])
    pos = df[df["pauca"]]
    neg = df[df["negative"]]
    fig, ax = plt.subplots(figsize=(5.2, 4.2))
    ax.scatter(neg["x"], neg["y"], s=2, c="0.8", lw=0, label="negative")
    sc = ax.scatter(pos["x"], pos["y"], c=pos["year"], s=12, lw=0,
                    cmap="viridis")
    centre = pos[["x", "y"]].to_numpy().mean(axis=0)
    ax.scatter(*centre, marker="*", s=160, c="k", zorder=5)
    ax.add_patch(plt.Circle(centre, 6000, fill=False, ls=":", lw=0.8, ec="k"))
    ax.set_aspect("equal")
    ax.set_xlabel("UTM X (m)"); ax.set_ylabel("UTM Y (m)")
    fig.colorbar(sc, ax=ax, label="year of first detection", shrink=0.8)
    fig.savefig(outdir / "figure3_ibiza_positives.png")
    plt.close(fig)


def figure4(table_csv: Path, outdir: Path) -> None:
    """Estimated year of introduction by model (points: best; bars: range)."""
    if not table_csv.exists():
        print(f"figure 4 skipped: {table_csv} not found")
        return
    t = pd.read_csv(table_csv)
    fig, axes = plt.subplots(2, 1, figsize=(5.6, 5.0), sharex=False)
    for ax, island, band in zip(axes, ["Mallorca", "Ibiza"],
                                [(2012, 2018), (1985, 2000)]):
        sub = t[t["island"].str.lower().str.startswith(island[:3].lower())]
        sub = sub.iloc[::-1]
        y = np.arange(len(sub))
        colours = [MAIN if m else SUPPORT for m in sub["main_model"].astype(bool)]
        ax.axvspan(*band, color="0.9", zorder=0)
        ax.hlines(y, sub["low"], sub["high"], color=colours, lw=2)
        ax.scatter(sub["best"], y, color=colours, s=22, zorder=3)
        ax.set_yticks(y); ax.set_yticklabels(sub["model"], fontsize=6)
        ax.set_title(f"({'ab'[list(axes).index(ax)]}) {island}", loc="left")
        ax.set_xlabel("year of introduction")
        det = cfg.FIRST_DETECTION_MALLORCA if island == "Mallorca" else 2016
        ax.axvline(det, ls=":", c="k", lw=0.8)
    fig.tight_layout()
    fig.savefig(outdir / "figure4_dates_by_model.png")
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--survey", default=cfg.SURVEY_FILE)
    ap.add_argument("--results", default="results")
    ap.add_argument("--outdir", default="figures")
    ap.add_argument("--summary-table", default="results/table3_dates.csv")
    ap.add_argument("--figures", nargs="*", type=int, default=[1, 2, 3, 4])
    args = ap.parse_args()

    outdir = Path(args.outdir); outdir.mkdir(parents=True, exist_ok=True)
    results = Path(args.results)

    if 1 in args.figures or 2 in args.figures:
        mal = load_survey(args.survey).island("Mallorca")
    if 1 in args.figures:
        figure1(mal, outdir)
    if 2 in args.figures:
        figure2(results, outdir)
    if 3 in args.figures:
        figure3(load_survey(args.survey).island("Eivissa"), outdir)
    if 4 in args.figures:
        figure4(Path(args.summary_table), outdir)
    print("figures written to", outdir)


if __name__ == "__main__":
    main()
