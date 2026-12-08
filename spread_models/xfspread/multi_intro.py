"""Supporting scenario: several introductions of infected planting material in
Ibiza (Section 2.7).

One introduction is placed in each of the N largest 1 km groups of positives
(N = 5-71), spread over a 10-year planting window from year T0. Each focus then
grows locally at the radius given by the 99th percentile of infection distances
in the host-SEIR simulations (about 130 m/yr), and new foci are seeded about
5 km away (normal, SD 1 km) at 0.5 jumps/yr.

Caveat recorded in the text: the N locations are taken from the data
themselves, which is equivalent to adding about 2N parameters to the model. The
gain in fit is smaller than those parameters would cost under AIC, so this
scenario is "as compatible with the data" as a single old introduction, not
better.
"""
from __future__ import annotations

import numpy as np

from . import config as cfg
from .spatial import single_linkage_groups, group_summary


def seed_locations(positive_xy: np.ndarray, n_foci: int,
                   cluster_m: float = cfg.MULTI_CLUSTER_KM * 1000.0) -> np.ndarray:
    """Centres of the n_foci largest groups of positives."""
    labels = single_linkage_groups(positive_xy, cluster_m)
    groups = group_summary(positive_xy, labels)
    return np.array([g["centroid"] for g in groups[:n_foci]])


def simulate(seeds: np.ndarray,
             t0: int,
             years: int,
             rng: np.random.Generator,
             land_test,
             window: int = cfg.MULTI_PLANTING_WINDOW_Y,
             growth_m_per_y: float = cfg.MULTI_LOCAL_GROWTH_M_PER_Y,
             jumps_per_year: float = cfg.MULTI_JUMPS_PER_YEAR,
             jump_mean_m: float = cfg.MULTI_JUMP_MEAN_M,
             jump_sd_m: float = cfg.MULTI_JUMP_SD_M):
    """Grow a set of circular foci from staggered planting dates.

    land_test(xy) -> bool array: whether each point falls on land that holds
    hosts. Returns a list of (year, centres, radii_m), one per simulated year.
    """
    plant_year = t0 + rng.integers(0, window, size=len(seeds))
    centres = list(map(np.asarray, seeds))
    start = list(plant_year)
    out = []

    for year in range(t0, t0 + years + 1):
        active = [i for i, s in enumerate(start) if year >= s]
        radii = np.array([(year - start[i]) * growth_m_per_y for i in active])
        cen = np.array([centres[i] for i in active]) if active else np.empty((0, 2))

        # long-distance jumps out of the already infected area
        if active and rng.random() < jumps_per_year:
            k = rng.integers(0, len(active))
            ang = rng.uniform(0, 2 * np.pi)
            dist = rng.normal(jump_mean_m, jump_sd_m)
            new = cen[k] + dist * np.array([np.cos(ang), np.sin(ang)])
            if bool(np.atleast_1d(land_test(new[None, :]))[0]):
                centres.append(new)
                start.append(year)

        out.append({"year": year, "centres": cen, "radii_m": radii})
    return out


def infected_mask(sample_xy: np.ndarray, centres: np.ndarray,
                  radii_m: np.ndarray) -> np.ndarray:
    """Which samples fall inside any focus."""
    if not len(centres):
        return np.zeros(len(sample_xy), bool)
    d = np.linalg.norm(sample_xy[:, None, :] - centres[None, :, :], axis=2)
    return (d <= radii_m[None, :]).any(axis=1)
