"""Main model: the basic (isotropic) landscape model of Chapman et al. (2025),
fitted by ABC to Apulian surveillance and remote-sensing data and estimating
the ST53 introduction in Apulia at 2003 (95% CI 2000-2009).

Chapman D, Occhibove F, Bullock JM, Beck PSA, Navas-Cortes JA, White SM (2025).
Modelling plant disease spread and containment: simulation and approximate
Bayesian computation for Xylella fastidiosa in Puglia, Italy.
PLoS Comput Biol 21(10): e1013539. https://doi.org/10.1371/journal.pcbi.1013539

Annual steps on 200 x 200 m cells holding N = 364 * Omega trees. Trees move
S -> IA (asymptomatic, non-infective) -> IS (symptomatic) -> ID (desiccated).

    P_{S->IA}(i,t) = 1 - exp( -beta * sum_j K(i,j) (I_S,j + b_D I_D,j) / N_j )
    K(i,j) = (1-L) exp(-d^2 / (2 m_short^2)) + L exp(-d / m_long)

IA trees become symptomatic with annual probability 1 - exp(-1/T_A);
symptomatic trees desiccate with probability 1 - exp(-1/T_D) after a fixed
delay tau = 3 years.

The convolution with K is done by FFT on the cell grid, which makes a
full-island run of ~100 years a matter of seconds.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.signal import fftconvolve

from . import config as cfg


# --------------------------------------------------------------------------
# Parameter draws
# --------------------------------------------------------------------------
def _lognormal_from_median_ci(median: float, ci: tuple, rng, size=None):
    """Log-normal matching a published median and 95% interval."""
    mu = np.log(median)
    sigma = (np.log(ci[1]) - np.log(ci[0])) / (2 * 1.959963985)
    return rng.lognormal(mu, sigma, size)


def draw_parameters(rng: np.random.Generator, p: cfg.ChapmanPriors = cfg.CHAPMAN) -> dict:
    """One parameter set drawn from the published estimates."""
    return {
        "m_short_m": 1000.0 * _lognormal_from_median_ci(
            p.m_short_median_km, p.m_short_ci_km, rng),
        "m_long_m": 1000.0 * _lognormal_from_median_ci(
            p.m_long_median_km, p.m_long_ci_km, rng),
        "beta": float(rng.normal(p.beta_mean, p.beta_sd)),
        "T_A": float(max(0.05, rng.normal(p.TA_mean, p.TA_sd))),
        "T_D": float(max(0.05, rng.normal(p.TD_mean, p.TD_sd))),
        "b_D": float(rng.uniform(*p.bD_range)),
        "L": p.L,
        "tau": p.tau_desiccation_delay_y,
    }


# --------------------------------------------------------------------------
# Landscape
# --------------------------------------------------------------------------
@dataclass
class Landscape:
    """Host grid: N[i, j] trees per cell, with the cell origin in projected m."""
    N: np.ndarray            # (ny, nx) trees per cell, 0 where there is no host
    x0: float
    y0: float
    cell_m: float = cfg.CHAPMAN_CELL_M

    @property
    def shape(self):
        return self.N.shape

    def index_of(self, xy: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        xy = np.atleast_2d(np.asarray(xy, float))
        j = np.floor((xy[:, 0] - self.x0) / self.cell_m).astype(int)
        i = np.floor((xy[:, 1] - self.y0) / self.cell_m).astype(int)
        return i, j

    def inside(self, i, j):
        ny, nx = self.shape
        return (i >= 0) & (i < ny) & (j >= 0) & (j < nx)

    def area_km2(self, mask: np.ndarray) -> float:
        return float(mask.sum()) * (self.cell_m / 1000.0) ** 2


def landscape_from_samples(sample_xy: np.ndarray,
                           cell_m: float = cfg.CHAPMAN_CELL_M,
                           omega: float = cfg.OMEGA_BALEARIC,
                           buffer_m: float = cfg.OMEGA_BUFFER_M,
                           pad_m: float = 5000.0) -> Landscape:
    """Host cover Omega assigned to every land cell within buffer_m of a sample.

    ASSUMPTION: no host map is available for the Balearic landscape, so host
    cover is uniform (Omega = 0.25, about 91 trees per cell) over the sampled
    part of the island. A land-use layer would replace this.
    """
    x0 = np.floor((sample_xy[:, 0].min() - pad_m) / cell_m) * cell_m
    y0 = np.floor((sample_xy[:, 1].min() - pad_m) / cell_m) * cell_m
    x1 = np.ceil((sample_xy[:, 0].max() + pad_m) / cell_m) * cell_m
    y1 = np.ceil((sample_xy[:, 1].max() + pad_m) / cell_m) * cell_m
    nx = int((x1 - x0) / cell_m)
    ny = int((y1 - y0) / cell_m)

    occupied = np.zeros((ny, nx), bool)
    j = np.floor((sample_xy[:, 0] - x0) / cell_m).astype(int)
    i = np.floor((sample_xy[:, 1] - y0) / cell_m).astype(int)
    ok = (i >= 0) & (i < ny) & (j >= 0) & (j < nx)
    occupied[i[ok], j[ok]] = True

    # dilate by buffer_m
    r = int(np.ceil(buffer_m / cell_m))
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    disc = (xx ** 2 + yy ** 2) <= r ** 2
    host = fftconvolve(occupied.astype(float), disc.astype(float),
                       mode="same") > 0.5

    N = np.where(host, cfg.CHAPMAN_TREES_PER_FULL_CELL * omega, 0.0)
    return Landscape(N, x0, y0, cell_m)


def dispersal_kernel(params: dict, cell_m: float, radius_cells: int | None = None,
                     normalisation: str = "unit_peak"):
    """Discretised K(i, j).

    normalisation
      "unit_peak" (default): the kernel is used exactly as written, so
        K(d = 0) = 1 and beta is the transmission coefficient on that scale.
        This is the form that reproduces the published Apulian front speed of
        5.7-7.2 km/yr (see front_speed_km_per_year below).
      "unit_sum": K is rescaled to sum to 1 over the grid, i.e. beta becomes a
        per-tree contact number. This slows spread by more than two orders of
        magnitude and does NOT reproduce Apulia; it is kept only so that the
        sensitivity of the result to this choice can be shown.
    """
    if radius_cells is None:
        radius_cells = int(np.ceil(6.0 * params["m_long_m"] / cell_m))
        radius_cells = max(radius_cells, 5)
    r = radius_cells
    yy, xx = np.mgrid[-r:r + 1, -r:r + 1]
    d = np.hypot(xx, yy) * cell_m
    L = params["L"]
    K = ((1.0 - L) * np.exp(-d ** 2 / (2.0 * params["m_short_m"] ** 2))
         + L * np.exp(-d / params["m_long_m"]))
    if normalisation == "unit_sum":
        K = K / K.sum()
    elif normalisation != "unit_peak":
        raise ValueError(f"unknown kernel normalisation: {normalisation}")
    return K


# --------------------------------------------------------------------------
# Simulation
# --------------------------------------------------------------------------
def simulate(landscape: Landscape,
             source_xy: np.ndarray,
             n_years: int,
             rng: np.random.Generator,
             params: dict | None = None,
             record: bool = True,
             normalisation: str = "unit_peak"):
    """Run the model for n_years from a single asymptomatic tree at source_xy.

    Returns a list of dicts, one per year, each with the S/IA/IS/ID arrays and
    the infected mask (any tree not susceptible).
    """
    params = params or draw_parameters(rng)
    N = landscape.N
    ny, nx = N.shape
    host = N > 0

    S = N.copy()
    IA = np.zeros_like(N)
    # IS is tracked by age so that desiccation starts after the fixed delay tau
    tau = int(params["tau"])
    IS_age = [np.zeros_like(N) for _ in range(tau + 1)]
    ID = np.zeros_like(N)

    i0, j0 = landscape.index_of(source_xy)
    i0, j0 = int(i0[0]), int(j0[0])
    if not (0 <= i0 < ny and 0 <= j0 < nx and host[i0, j0]):
        raise ValueError("source falls outside the host landscape")
    S[i0, j0] -= 1.0
    IA[i0, j0] += 1.0

    K = dispersal_kernel(params, landscape.cell_m, normalisation=normalisation)
    p_sympt = 1.0 - np.exp(-1.0 / params["T_A"])
    p_dess = 1.0 - np.exp(-1.0 / params["T_D"])
    beta, bD = params["beta"], params["b_D"]

    out = []
    with np.errstate(invalid="ignore", divide="ignore"):
        for t in range(1, n_years + 1):
            IS_tot = sum(IS_age)
            src = np.where(N > 0, (IS_tot + bD * ID) / np.maximum(N, 1e-9), 0.0)
            pressure = fftconvolve(src, K, mode="same")
            p_inf = 1.0 - np.exp(-beta * np.clip(pressure, 0, None))
            new_IA = rng.binomial(np.round(S).astype(np.int64),
                                  np.clip(p_inf, 0, 1)).astype(float)

            # Only symptomatic trees that have been symptomatic for at least
            # tau years can desiccate; IS_age[tau] is the ">= tau" bucket.
            new_ID = rng.binomial(np.round(IS_age[tau]).astype(np.int64),
                                  p_dess).astype(float)
            IS_age[tau] -= new_ID
            ID += new_ID

            new_IS = rng.binomial(np.round(IA).astype(np.int64),
                                  p_sympt).astype(float)
            IA -= new_IS

            # age the symptomatic cohorts by one year
            IS_age[tau] = IS_age[tau] + IS_age[tau - 1]
            for k in range(tau - 1, 0, -1):
                IS_age[k] = IS_age[k - 1]
            IS_age[0] = new_IS

            S -= new_IA
            IA += new_IA

            infected = (IA + sum(IS_age) + ID) > 0
            if record:
                out.append({"year": t, "S": S.copy(), "IA": IA.copy(),
                            "IS": sum(IS_age).copy(), "ID": ID.copy(),
                            "infected": infected,
                            "prevalence": np.where(N > 0,
                                                   (IA + sum(IS_age) + ID)
                                                   / np.maximum(N, 1e-9), 0.0)})
    if not record:
        infected = (IA + sum(IS_age) + ID) > 0
        out.append({"year": n_years, "S": S, "IA": IA, "IS": sum(IS_age),
                    "ID": ID, "infected": infected,
                    "prevalence": np.where(N > 0, (IA + sum(IS_age) + ID)
                                           / np.maximum(N, 1e-9), 0.0)})
    return out, params


def median_parameters() -> dict:
    """Published medians / prior means, with no stochastic draw."""
    p = cfg.CHAPMAN
    return {
        "m_short_m": 1000 * p.m_short_median_km,
        "m_long_m": 1000 * p.m_long_median_km,
        "beta": p.beta_mean,
        "T_A": p.TA_mean,
        "T_D": p.TD_mean,
        "b_D": 0.5,
        "L": p.L,
        "tau": p.tau_desiccation_delay_y,
    }


def apulia_check(n_years: int = 10,
                 seed: int = 0,
                 omega: float = 1.0,
                 extent_km: float = 160.0,
                 normalisation: str = "unit_peak") -> dict:
    """Calibration check against Apulia: area occupied and front speed after
    n_years from a single introduction in a homogeneous landscape, with the
    published median parameters.

    Chapman et al. (2025) report a spread rate of 5.7 km/yr (95% CI 5.4-5.9)
    with containment and 7.2 km/yr (6.9-7.5) without it. A run that does not
    fall in that range means the model is not set up as published, and the
    dates derived from it should not be used: check `normalisation` first.
    """
    rng = np.random.default_rng(seed)
    n = int(extent_km * 1000 / cfg.CHAPMAN_CELL_M)
    N = np.full((n, n), cfg.CHAPMAN_TREES_PER_FULL_CELL * omega)
    land = Landscape(N, 0.0, 0.0)
    centre = np.array([extent_km * 500.0, extent_km * 500.0])
    states, _ = simulate(land, centre, n_years, rng,
                         params=median_parameters(), record=False,
                         normalisation=normalisation)
    inf = states[-1]["infected"]
    area = land.area_km2(inf)
    ii, jj = np.nonzero(inf)
    if len(ii):
        d = np.hypot((jj + 0.5) * land.cell_m + land.x0 - centre[0],
                     (ii + 0.5) * land.cell_m + land.y0 - centre[1])
        radius_km = float(np.quantile(d, 0.99)) / 1000.0
    else:
        radius_km = 0.0
    return {
        "years": n_years,
        "area_km2": area,
        "radius_km_q99": radius_km,
        "front_km_per_year": radius_km / n_years,
        "apulia_published_km_per_year": cfg.APULIA_SPREAD_KM_PER_YEAR,
        "normalisation": normalisation,
        "hit_boundary": bool(inf[0].any() or inf[-1].any()
                             or inf[:, 0].any() or inf[:, -1].any()),
    }
