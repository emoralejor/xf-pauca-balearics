"""Supporting model: the cell-based spread model of White et al. (Section 2.8).

White SM, Bullock JM, Hooftman DAP, Chapman DS (2017). Modelling the spread and
control of Xylella fastidiosa in the early stages of invasion in Apulia, Italy.
Biological Invasions 19: 1825-1837.
White SM, Navas-Cortes JA, Bullock JM, Boscia D, Chapman DS (2020). Estimating
the epidemiology of emerging Xylella fastidiosa outbreaks in olives.
Plant Pathology 69(8).

1 km2 cells, annual steps.
  short-range : 2-D exponential kernel (beta = 100 m), which passes about 5.4%
                of a cell's inoculum to each orthogonal neighbour per year;
  long-range  : 2-D Gaussian (SD 20 km), 1-5 dispersers per releasing cell,
                release probability rho * N, no landing at sea;
  within-cell : plot-level disease progression.

Two within-cell growth curves are implemented and they do not agree:
  "2020"  logistic, r = 1.48 /yr, seed 1/20000, ~50% of trees infected four
          years after onset - matches the observed plot progression but does
          not reproduce the Apulian extent at any rho;
  "2017"  Gompertz, ~97% of a cell infected after two years - reproduces the
          Apulian extent but not the plot progression.
"""
from __future__ import annotations

import numpy as np
from scipy.signal import fftconvolve

from . import config as cfg


# --------------------------------------------------------------------------
# Within-cell growth
# --------------------------------------------------------------------------
def logistic_rate(seed: float = cfg.WHITE_LOGISTIC_SEED,
                  t50: float = cfg.WHITE_LOGISTIC_T50_YEARS) -> float:
    """Logistic rate that takes `seed` to 50% in `t50` years.

    With the seed of one infected tree in 20,000 this gives r ~ 2.48 /yr, not
    the nominal 1.48 /yr quoted for the plot-level fit, which is defined on a
    larger initial inoculum. See config.WHITE_LOGISTIC_R.
    """
    return float(np.log((1.0 - seed) / seed) / t50)


def logistic_growth(y: np.ndarray, r: float | None = cfg.WHITE_LOGISTIC_R) -> np.ndarray:
    """One annual step of logistic growth of the infected fraction."""
    if r is None:
        r = logistic_rate()
    y = np.clip(y, 0.0, 1.0)
    return y * np.exp(r) / (1.0 + y * (np.exp(r) - 1.0))


def gompertz_growth(y: np.ndarray,
                    years_to_97: float = cfg.WHITE_GOMPERTZ_2017_YEARS_TO_97PCT,
                    seed: float = cfg.WHITE_LOGISTIC_SEED) -> np.ndarray:
    """One annual step of the faster 2017 growth (about 97% after two years)."""
    b = np.log(np.log(seed) / np.log(0.97)) / years_to_97
    y = np.clip(y, 1e-12, 1.0 - 1e-12)
    return np.exp(np.log(y) * np.exp(-b))


GROWTH = {"2020": logistic_growth, "2017": gompertz_growth}


# --------------------------------------------------------------------------
# Dispersal
# --------------------------------------------------------------------------
def short_range_kernel(cell_m: float = cfg.WHITE_CELL_M,
                       flow: float = cfg.WHITE_NEIGHBOUR_FLOW) -> np.ndarray:
    """3 x 3 stencil passing `flow` to each orthogonal neighbour."""
    K = np.zeros((3, 3))
    K[0, 1] = K[2, 1] = K[1, 0] = K[1, 2] = flow
    K[1, 1] = 1.0 - 4.0 * flow
    return K


def simulate(land_mask: np.ndarray,
             source_ij: tuple[int, int],
             n_years: int,
             rng: np.random.Generator,
             growth: str = "2020",
             rho: float = 0.0,
             cell_m: float = cfg.WHITE_CELL_M,
             seed_fraction: float = cfg.WHITE_LOGISTIC_SEED,
             record: bool = True):
    """Run the cell model on a boolean land mask. Returns the infected fraction
    per cell, per year."""
    grow = GROWTH[growth]
    K = short_range_kernel(cell_m)
    y = np.zeros(land_mask.shape, float)
    y[source_ij] = seed_fraction
    ny, nx = land_mask.shape
    sd_cells = cfg.WHITE_LONG_SD_M / cell_m
    out = []

    for t in range(1, n_years + 1):
        y = grow(y)
        y = fftconvolve(y, K, mode="same") * land_mask
        if rho > 0:
            releasing = np.argwhere(y > seed_fraction)
            if len(releasing):
                n_rel = rng.binomial(1, min(1.0, rho), size=len(releasing))
                for (i, j), rel in zip(releasing, n_rel):
                    if not rel:
                        continue
                    k = rng.integers(cfg.WHITE_DISPERSERS[0],
                                     cfg.WHITE_DISPERSERS[1] + 1)
                    di = rng.normal(0, sd_cells, k)
                    dj = rng.normal(0, sd_cells, k)
                    ii = np.clip(np.round(i + di).astype(int), 0, ny - 1)
                    jj = np.clip(np.round(j + dj).astype(int), 0, nx - 1)
                    for a, b in zip(ii, jj):
                        if land_mask[a, b] and y[a, b] < seed_fraction:
                            y[a, b] = seed_fraction      # no landing at sea
        y = np.clip(y, 0.0, 1.0) * land_mask
        if record:
            out.append({"year": t, "y": y.copy()})
    if not record:
        out.append({"year": n_years, "y": y})
    return out


def occupied_area_km2(y: np.ndarray, threshold: float = cfg.WHITE_LOGISTIC_SEED,
                      cell_m: float = cfg.WHITE_CELL_M) -> float:
    return float((y > threshold).sum()) * (cell_m / 1000.0) ** 2
