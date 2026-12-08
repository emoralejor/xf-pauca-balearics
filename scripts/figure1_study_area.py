#!/usr/bin/env python3
"""Figure 1 — Study area: the Balearic Islands in the western Mediterranean.

Reproduces Figure 1 of:
    Two independent introductions and decades of cryptic circulation:
    genomic epidemiology of Xylella fastidiosa subsp. pauca in the
    Balearic Islands.

Coastlines are downloaded from the Natural Earth vector repository
(1:10 m "land" layer) and cached next to this script on first run.

Usage
-----
    python figure1_study_area.py [--outdir DIR]

Requires: matplotlib, numpy  (tested with matplotlib 3.11, numpy 2.x)
"""

from __future__ import annotations

import argparse
import json
import math
import urllib.request
from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon as MplPoly, Rectangle

# --------------------------------------------------------------------------
# Natural Earth 1:10 m land polygons
# --------------------------------------------------------------------------
NE_URL = (
    "https://raw.githubusercontent.com/nvkelso/natural-earth-vector/"
    "master/geojson/ne_10m_land.geojson"
)
CACHE = Path(__file__).resolve().parent / "data"


def load_land() -> list[np.ndarray]:
    """Exterior rings of the Natural Earth 1:10 m land polygons."""
    CACHE.mkdir(exist_ok=True)
    local = CACHE / "ne_10m_land.geojson"
    if not local.exists():
        print(f"downloading {NE_URL} -> {local}")
        urllib.request.urlretrieve(NE_URL, local)
    gj = json.loads(local.read_text(encoding="utf-8"))
    rings: list[np.ndarray] = []
    for feature in gj["features"]:
        geom = feature["geometry"]
        parts = (
            [geom["coordinates"]]
            if geom["type"] == "Polygon"
            else geom["coordinates"]
        )
        for part in parts:
            rings.append(np.asarray(part[0], dtype=float))
    return rings


def island_at(rings: list[np.ndarray], lon: float, lat: float) -> np.ndarray:
    """Smallest land ring whose bounding box contains (lon, lat).

    Island outlines are taken from the coastline data itself rather than
    being digitised by hand, so the figure carries no hand-entered geometry.
    """
    best = None
    for ring in rings:
        x, y = ring[:, 0], ring[:, 1]
        if x.min() <= lon <= x.max() and y.min() <= lat <= y.max():
            area = (x.max() - x.min()) * (y.max() - y.min())
            if best is None or area < best[0]:
                best = (area, ring)
    if best is None:
        raise ValueError(f"no land polygon contains ({lon}, {lat})")
    return best[1]


# --------------------------------------------------------------------------
# Style
# --------------------------------------------------------------------------
BASE, SMALL, TICK = 9, 8, 7          # font size ladder (pt)
FOCAL = "#C1442F"                    # Balearic focus
REF = "#3F6690"                      # localities referred to in the text
META = "#6B6660"                     # country / island names
LAND_FC, LAND_EC = "#E8E6E1", "#9A958C"


def apply_style() -> None:
    plt.rcParams.update(
        {
            "font.size": BASE,
            "axes.labelsize": BASE,
            "axes.titlesize": BASE,
            "axes.titleweight": "normal",
            "axes.titlelocation": "left",
            "legend.fontsize": SMALL,
            "xtick.labelsize": TICK,
            "ytick.labelsize": TICK,
            "xtick.direction": "out",
            "ytick.direction": "out",
            "legend.frameon": False,
            "savefig.dpi": 400,
            "savefig.bbox": "tight",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def panel_letter(ax, letter: str, dx: float = -0.06, dy: float = 1.04) -> None:
    ax.text(
        dx, dy, letter, transform=ax.transAxes, fontsize=BASE + 1,
        fontweight="bold", ha="left", va="bottom",
    )


def draw_land(ax, rings, lon0, lon1, lat0, lat1) -> None:
    """Fill land inside the window; equirectangular with latitude correction."""
    for ring in rings:
        x, y = ring[:, 0], ring[:, 1]
        if x.max() < lon0 or x.min() > lon1 or y.max() < lat0 or y.min() > lat1:
            continue
        ax.add_patch(
            MplPoly(ring, closed=True, facecolor=LAND_FC,
                    edgecolor=LAND_EC, linewidth=0.4, zorder=1)
        )
    ax.set_xlim(lon0, lon1)
    ax.set_ylim(lat0, lat1)
    ax.set_aspect(1.0 / math.cos(math.radians((lat0 + lat1) / 2)))
    ax.set_xticks([])
    ax.set_yticks([])


# --------------------------------------------------------------------------
# Figure
# --------------------------------------------------------------------------
def build_figure(rings: list[np.ndarray]):
    ibiza = island_at(rings, 1.43, 38.98)
    mallorca = island_at(rings, 3.00, 39.60)

    fig, (ax_a, ax_b) = plt.subplots(
        1, 2, figsize=(7.2, 3.3), gridspec_kw={"width_ratios": [1.25, 1]}
    )

    # ---- (a) western Mediterranean -------------------------------------
    draw_land(ax_a, rings, -10.5, 21.5, 33.0, 47.5)
    for ring in (ibiza, mallorca):
        ax_a.add_patch(
            MplPoly(ring, closed=True, facecolor=FOCAL,
                    edgecolor=FOCAL, linewidth=0.5, zorder=3)
        )
    # window shown in panel (b)
    ax_a.add_patch(
        Rectangle((0.8, 38.4), 3.8, 2.0, fill=False,
                  edgecolor=FOCAL, linewidth=1.0, zorder=4)
    )
    ax_a.annotate(
        "Balearic Islands", xy=(2.2, 38.3), xytext=(1.0, 35.3),
        color=FOCAL, fontsize=SMALL, ha="center", va="top", zorder=6,
        arrowprops=dict(arrowstyle="-", color=FOCAL, linewidth=0.7),
    )
    for lon, lat, label, ha, dx, dy in [
        (18.1, 40.3, "Apulia", "right", -0.7, -0.9),
        (7.5, 43.8, "Menton", "left", 0.7, 0.3),
    ]:
        ax_a.plot(lon, lat, "o", ms=4.5, color=REF, zorder=5)
        ax_a.text(lon + dx, lat + dy, label, color=REF,
                  fontsize=SMALL, ha=ha, va="center", zorder=5)
    for lon, lat, label in [
        (-4.2, 40.2, "SPAIN"), (2.3, 46.4, "FRANCE"), (12.3, 43.3, "ITALY"),
        (2.5, 33.9, "ALGERIA"), (9.5, 34.5, "TUNISIA"),
    ]:
        ax_a.text(lon, lat, label, color=META, fontsize=TICK,
                  ha="center", va="center", zorder=2)
    ax_a.set_title("Western Mediterranean")
    panel_letter(ax_a, "a")

    # ---- (b) Balearic archipelago --------------------------------------
    draw_land(ax_b, rings, 0.75, 4.55, 38.45, 40.35)
    for ring in (ibiza, mallorca):
        ax_b.add_patch(
            MplPoly(ring, closed=True, facecolor=FOCAL, edgecolor=FOCAL,
                    alpha=0.32, linewidth=0.9, zorder=3)
        )
    ax_b.annotate(
        "Ibiza\nST80", xy=(1.42, 38.97), xytext=(1.05, 39.75),
        color=FOCAL, fontsize=8.5, ha="center", va="center",
        zorder=6, linespacing=1.15,
        arrowprops=dict(arrowstyle="-", color=FOCAL, linewidth=0.7),
    )
    ax_b.plot(2.90, 39.64, "o", ms=5.5, color=FOCAL,
              markeredgecolor="white", markeredgewidth=0.7, zorder=7)
    ax_b.annotate(
        "Sencelles\nST53", xy=(2.90, 39.64), xytext=(2.55, 40.12),
        color=FOCAL, fontsize=8.5, ha="center", va="center",
        zorder=6, linespacing=1.15,
        arrowprops=dict(arrowstyle="-", color=FOCAL, linewidth=0.7),
    )
    ax_b.text(3.15, 39.38, "Mallorca", color=META, fontsize=SMALL,
              ha="center", va="center", zorder=6)
    ax_b.text(4.05, 39.92, "Menorca", color=META, fontsize=7.5,
              ha="center", va="center", zorder=6)

    # 50 km scale bar, at the mean latitude of the window
    km, lat_mid = 50, 39.4
    deg = km / (111.32 * math.cos(math.radians(lat_mid)))
    x0 = 3.55
    ax_b.plot([x0, x0 + deg], [38.60, 38.60], color="black",
              linewidth=1.8, solid_capstyle="butt", zorder=7)
    ax_b.text(x0 + deg / 2, 38.65, f"{km} km", fontsize=TICK,
              ha="center", va="bottom", color="black", zorder=7)
    ax_b.set_title("Balearic archipelago")
    panel_letter(ax_b, "b")

    fig.tight_layout()
    return fig


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--outdir", type=Path, default=Path(__file__).resolve().parent,
        help="directory to write Figure1.png and Figure1.pdf into",
    )
    args = parser.parse_args()

    apply_style()
    fig = build_figure(load_land())
    args.outdir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "pdf"):
        out = args.outdir / f"Figure1.{ext}"
        fig.savefig(out)
        print(f"wrote {out}")
    plt.close(fig)


if __name__ == "__main__":
    main()
