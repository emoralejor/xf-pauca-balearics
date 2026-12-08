#!/usr/bin/env python3
"""Figure S1 - Host plant distribution of X. fastidiosa subsp. pauca positives.

Reads the official Balearic surveillance extraction and the species-code
domain table, counts positive samples by host species for each island, and
writes FigureS1.png and FigureS1.pdf.

Neither input file is held in this repository: the surveillance extraction
contains personal data on landholders and is not redistributable. Request it
from the Conselleria d'Agricultura, Pesca i Medi Natural (Govern Balear).

Classification (Supporting Information, Section S4.2.1):
  Ibiza     every sample with a positive final result, all treated as ST80
            (all 153 typed isolates from the island were subsp. pauca).
  Mallorca  samples typed as pauca, alone or with multiplex, with a positive
            final result.

Usage:
  python figureS1_hosts.py --survey "45.Mostreig 15_07_2026.xlsx" \
      --species Domini_especies_2022_final.xlsx --outdir figures/
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

BAR = "#3B6FA0"


def _code(v) -> str:
    """Canonical form of a cell: 375, "375", 375.0 and "375.0" all give "375"."""
    t = str(v).strip()
    try:
        f = float(t)
        if f == int(f):
            return str(int(f))
    except (TypeError, ValueError):
        pass
    return t


def _host(v, code2name: dict) -> str | None:
    """Resolve a host cell to a species name.

    The ESPECIE column is read as numeric species codes by some versions of
    pandas/openpyxl and as the resolved species names by others, so accept
    both. A numeric code absent from the domain table resolves to None.
    """
    c = _code(v)
    if c in code2name:
        return code2name[c]
    if c.replace(".", "", 1).isdigit():
        return None
    return c.replace("europaeae var.", "europaea").strip() or None


def load_counts(survey: Path, species: Path) -> pd.DataFrame:
    df = pd.read_excel(survey, sheet_name="Mostreig")
    dom = pd.read_excel(species, sheet_name="Domini_especies_2022_final")
    code2name = dict(
        zip(dom["CODI"].map(_code), dom["ESPECIE"].astype(str).str.strip())
    )

    df["illa"] = df["ILLA"].astype(str).str.strip().str.upper()
    df["res"] = df["RESULTAT_L"].astype(str).str.strip().str.upper()
    df["typ"] = df["IAS_CSIC_R"].astype(str).str.strip().str.upper()

    ibz = df[(df.illa == "EIVISSA") & (df.res == "POSITIU")].copy()
    mal = df[
        df.typ.isin(["PAUCA", "PAUCA I MULTIPLEX"])
        & (df.res == "POSITIU")
        & df.illa.str.startswith("MALLORCA")
    ].copy()

    rows = []
    for island, d in (("Ibiza", ibz), ("Mallorca", mal)):
        d["host"] = d["ESPECIE"].map(lambda v: _host(v, code2name))
        unmapped = int(d["host"].isna().sum())
        if unmapped:
            print(f"  {island}: {unmapped} positives with an unmapped species code")
        for host, n in d["host"].dropna().value_counts().items():
            rows.append(
                {"island": island, "host": host, "n": int(n),
                 "total_positives": len(d)}
            )
    return pd.DataFrame(rows)


def build_figure(counts: pd.DataFrame):
    plt.rcParams.update(
        {
            "font.size": 9,
            "axes.titlesize": 9,
            "axes.labelsize": 9,
            "xtick.labelsize": 7,
            "ytick.labelsize": 7.5,
            "savefig.dpi": 400,
            "savefig.bbox": "tight",
            "pdf.fonttype": 42,
            "axes.spines.top": False,
            "axes.spines.right": False,
        }
    )
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.6), gridspec_kw={"wspace": 1.05})
    for ax, island, letter in zip(axes, ["Ibiza", "Mallorca"], ["A", "B"]):
        s = counts[counts.island == island].sort_values("n")
        ax.barh(range(len(s)), s.n, color=BAR, height=0.70)
        for i, v in enumerate(s.n):
            ax.text(v + s.n.max() * 0.02, i, str(v), va="center",
                    fontsize=7, color="#333333")
        ax.set_yticks(range(len(s)))
        ax.set_yticklabels(s.host, fontstyle="italic")
        ax.set_xlabel("No. of positive samples")
        ax.set_title(f"{island}  (n = {s.n.sum()})", loc="left")
        ax.set_xlim(0, s.n.max() * 1.18)
        ax.margins(y=0.03)
        ax.text(-0.02, 1.07, letter, transform=ax.transAxes, fontsize=10,
                fontweight="bold", ha="right", va="bottom")
    return fig


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--survey", type=Path, required=True,
                    help="official surveillance extraction (.xlsx)")
    ap.add_argument("--species", type=Path, required=True,
                    help="species code domain table (.xlsx)")
    ap.add_argument("--outdir", type=Path, default=Path("figures"))
    args = ap.parse_args()

    counts = load_counts(args.survey, args.species)
    args.outdir.mkdir(parents=True, exist_ok=True)
    counts.to_csv(args.outdir / "FigureS1_host_counts.csv", index=False)

    fig = build_figure(counts)
    for ext in ("png", "pdf"):
        out = args.outdir / f"FigureS1.{ext}"
        fig.savefig(out)
        print(f"wrote {out}")
    plt.close(fig)


if __name__ == "__main__":
    main()
