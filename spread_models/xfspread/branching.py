"""Individual-based spread on a host lattice (Sections 2.4 and 2.6).

Hosts are assumed continuously available at one host per 7 x 7 m cell
(~200 hosts/ha). Each infectious host makes Poisson(R) transmission attempts
per year at kernel distances and uniform random angles; an attempt landing on
an already occupied (infected) cell is lost.

Two variants:

simulate_branching
    no latency, no removal; every infected host transmits every year at rate R
    (used for the ABC fit of the mixture kernel).

simulate_seir
    the host dynamics of Gimenez-Romero et al. (2023): a latent period of
    1 year (p = 0.76) or 2 years (p = 0.24), mean 1.24 years; an infectious
    period of round(N(3.61, 0.8)) years, minimum 1; removal afterwards, with
    dead hosts not reinfected; Poisson(R0 / tau_I) attempts per infectious
    host and year (5.8 for R0 = 21, 9.2 for R0 = 33).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.spatial import cKDTree

from . import config as cfg
from .kernels import displacements


def _cell_key(xy: np.ndarray, cell_m: float) -> np.ndarray:
    c = np.floor(xy / cell_m).astype(np.int64)
    return c[:, 0] * 2_000_000_003 + c[:, 1]


@dataclass
class SpreadState:
    """Infected hosts, their cell keys and their year of infection."""
    xy: np.ndarray
    year: np.ndarray
    occupied: set = field(default_factory=set)

    def __len__(self) -> int:
        return len(self.xy)

    def radius_from(self, source: np.ndarray) -> float:
        if not len(self.xy):
            return 0.0
        return float(np.max(np.linalg.norm(self.xy - source, axis=1)))


def simulate_branching(source_xy: np.ndarray,
                       R: float,
                       p_long: float,
                       n_years: int,
                       rng: np.random.Generator,
                       cell_m: float = cfg.HOST_CELL_M,
                       max_hosts: int = 2_000_000,
                       record_years: bool = True) -> list[SpreadState]:
    """Spread with no latency and no removal. Returns the state after each year."""
    source_xy = np.asarray(source_xy, float).reshape(2)
    xy = source_xy[None, :].copy()
    year = np.zeros(1)
    occupied = set(_cell_key(xy, cell_m).tolist())
    states = []

    for t in range(1, n_years + 1):
        n_attempts = rng.poisson(R, size=len(xy))
        total = int(n_attempts.sum())
        if total:
            parents = np.repeat(xy, n_attempts, axis=0)
            new_xy = parents + displacements(total, p_long, rng)
            keys = _cell_key(new_xy, cell_m)
            keep = np.zeros(len(keys), bool)
            for i, k in enumerate(keys):
                if k not in occupied:
                    occupied.add(int(k))
                    keep[i] = True
            if keep.any():
                xy = np.vstack([xy, new_xy[keep]])
                year = np.r_[year, np.full(int(keep.sum()), t)]
        if record_years:
            states.append(SpreadState(xy.copy(), year.copy(), occupied))
        if len(xy) > max_hosts:
            break
    if not record_years:
        states.append(SpreadState(xy, year, occupied))
    return states


def simulate_seir(source_xy: np.ndarray,
                  R0: float,
                  p_long: float,
                  n_years: int,
                  rng: np.random.Generator,
                  cell_m: float = cfg.HOST_CELL_M,
                  tau_I: float = cfg.GR_INFECTIOUS_MEAN,
                  max_hosts: int = 2_000_000) -> list[SpreadState]:
    """Spread with host latency, a finite infectious period and removal."""
    rate = R0 / tau_I
    source_xy = np.asarray(source_xy, float).reshape(2)

    xy = source_xy[None, :].copy()
    infected_year = np.zeros(1)
    # year at which each host starts and stops transmitting
    start = np.array([_draw_latency(rng, 1)[0]])
    stop = start + _draw_infectious(rng, 1)
    occupied = set(_cell_key(xy, cell_m).tolist())
    states = []

    for t in range(1, n_years + 1):
        active = (t >= start) & (t < stop)
        n_attempts = np.zeros(len(xy), dtype=np.int64)
        if active.any():
            n_attempts[active] = rng.poisson(rate, size=int(active.sum()))
        total = int(n_attempts.sum())
        if total:
            parents = np.repeat(xy, n_attempts, axis=0)
            new_xy = parents + displacements(total, p_long, rng)
            keys = _cell_key(new_xy, cell_m)
            keep = np.zeros(len(keys), bool)
            for i, k in enumerate(keys):
                if k not in occupied:
                    occupied.add(int(k))
                    keep[i] = True
            if keep.any():
                k = int(keep.sum())
                xy = np.vstack([xy, new_xy[keep]])
                infected_year = np.r_[infected_year, np.full(k, t)]
                s = t + _draw_latency(rng, k)
                start = np.r_[start, s]
                stop = np.r_[stop, s + _draw_infectious(rng, k)]
        states.append(SpreadState(xy.copy(), infected_year.copy(), occupied))
        if len(xy) > max_hosts:
            break
    return states


def _draw_latency(rng: np.random.Generator, n: int) -> np.ndarray:
    """1 year with probability 0.76, else 2 years (mean 1.24)."""
    return np.where(rng.random(n) < cfg.GR_LATENCY_P1, 1, 2).astype(float)


def _draw_infectious(rng: np.random.Generator, n: int) -> np.ndarray:
    d = np.round(rng.normal(cfg.GR_INFECTIOUS_MEAN, cfg.GR_INFECTIOUS_SD, n))
    return np.maximum(d, 1.0)


def years_to_reach_groups(source_xy: np.ndarray,
                          groups: list[dict],
                          R: float,
                          p_long: float,
                          rng: np.random.Generator,
                          seir: bool = False,
                          max_years: int = cfg.ABC_MAX_YEARS,
                          radius_m: float = cfg.GROUP_REACHED_RADIUS_M) -> float:
    """Years until an infection falls within radius_m of every group.

    Returns np.inf if the groups are not all reached within max_years.
    """
    trees = [cKDTree(g["points"]) for g in groups]
    if seir:
        states = simulate_seir(source_xy, R0=R, p_long=p_long,
                               n_years=max_years, rng=rng)
    else:
        states = simulate_branching(source_xy, R=R, p_long=p_long,
                                    n_years=max_years, rng=rng)
    for t, st in enumerate(states, start=1):
        reached = all(tree.query(st.xy, k=1)[0].min() <= radius_m for tree in trees)
        if reached:
            return float(t)
    return float("inf")
