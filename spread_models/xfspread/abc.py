"""Rejection ABC fit of the mixture kernel and of the date of introduction in
Sencelles (Section 2.5).

For every (p, R) combination, 15 replicate simulations are run from the
inferred source. From the year all six groups are reached, each simulated year
is compared with the four observed summary statistics; the year with the
smallest distance is kept, and the 15% of simulations closest to the data are
accepted. The number of years from introduction to that best-fitting year,
subtracted from the year of first detection (2024), gives the date of
introduction.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from . import config as cfg
from .branching import simulate_branching
from .spatial import summary_statistics


@dataclass
class ABCResult:
    table: pd.DataFrame          # one row per simulation
    accepted: pd.DataFrame
    observed: dict

    def date_summary(self, first_detection: int = cfg.FIRST_DETECTION_MALLORCA):
        y = self.accepted["years_to_fit"].to_numpy(float)
        return {
            "n_accepted": int(len(y)),
            "years_median": float(np.median(y)),
            "years_q05": float(np.quantile(y, 0.05)),
            "years_q95": float(np.quantile(y, 0.95)),
            "introduction_median": first_detection - float(np.median(y)),
            "introduction_q05": first_detection - float(np.quantile(y, 0.95)),
            "introduction_q95": first_detection - float(np.quantile(y, 0.05)),
            "p_shares": self.accepted["p"].value_counts(normalize=True).to_dict(),
        }


def abc_distance(sim: dict, obs: dict,
                 ring_scale: float = cfg.OUTER_RING_SCALE) -> float:
    """d = sqrt( sum_k ((s_k - o_k)/o_k)^2  +  (n_out / 20)^2 )."""
    keys = ("prev_within_500m", "frac_cells_positive",
            "mean_prev_in_positive_cells")
    acc = 0.0
    for k in keys:
        s, o = sim[k], obs[k]
        if not np.isfinite(s) or not o:
            return np.inf
        acc += ((s - o) / o) ** 2
    acc += (sim["positives_0_5_to_5km"] / ring_scale) ** 2
    return float(np.sqrt(acc))


def _simulated_statistics(state_xy: np.ndarray,
                          sample_xy: np.ndarray,
                          sensitivity: float,
                          rng: np.random.Generator,
                          latent_xy: np.ndarray | None = None) -> dict:
    """Score the real sampling design against a simulated infected set.

    A sample is positive if its location falls within half a host cell of an
    infected host (and, under imperfect detection, if the host is past the
    latent period and the test detects it).
    """
    if latent_xy is not None and len(latent_xy):
        infected = np.vstack([state_xy, latent_xy])
        detectable = np.r_[np.ones(len(state_xy), bool),
                           np.zeros(len(latent_xy), bool)]
    else:
        infected = state_xy
        detectable = np.ones(len(state_xy), bool)

    tree = cKDTree(infected)
    d, idx = tree.query(sample_xy, k=1)
    hit = d <= cfg.HOST_CELL_M / 2.0
    pos = hit & detectable[idx]
    if sensitivity < 1.0:
        pos = pos & (rng.random(len(pos)) < sensitivity)

    return summary_statistics(sample_xy[pos], sample_xy[~pos])


def run_abc(source_xy: np.ndarray,
            groups: list[dict],
            sample_xy: np.ndarray,
            observed: dict | None = None,
            p_grid=cfg.ABC_P_GRID,
            R_grid=cfg.ABC_R_GRID,
            replicates: int = cfg.ABC_REPLICATES,
            max_years: int = cfg.ABC_MAX_YEARS,
            sensitivity: float = 1.0,
            latency_years: int = 0,
            seed: int = cfg.RANDOM_SEED,
            progress=None) -> ABCResult:
    observed = observed or cfg.OBS_SUMMARY
    trees = [cKDTree(g["points"]) for g in groups]
    rows = []
    rng_master = np.random.default_rng(seed)

    total = len(p_grid) * len(R_grid) * replicates
    done = 0
    for p in p_grid:
        for R in R_grid:
            for rep in range(replicates):
                rng = np.random.default_rng(rng_master.integers(2**63))
                states = simulate_branching(source_xy, R=R, p_long=p,
                                            n_years=max_years, rng=rng)
                # first year all six groups are reached
                t_all = None
                for t, st in enumerate(states, start=1):
                    if all(tr.query(st.xy, k=1)[0].min()
                           <= cfg.GROUP_REACHED_RADIUS_M for tr in trees):
                        t_all = t
                        break
                if t_all is None:
                    rows.append(dict(p=p, R=R, rep=rep, years_to_groups=np.nan,
                                     years_to_fit=np.nan, distance=np.inf))
                    done += 1
                    continue

                best_d, best_t, best_stats = np.inf, np.nan, {}
                for t in range(t_all, len(states) + 1):
                    st = states[t - 1]
                    if latency_years:
                        infectious = st.year <= (t - latency_years)
                        sim_stats = _simulated_statistics(
                            st.xy[infectious], sample_xy, sensitivity, rng,
                            latent_xy=st.xy[~infectious])
                    else:
                        sim_stats = _simulated_statistics(
                            st.xy, sample_xy, sensitivity, rng)
                    d = abc_distance(sim_stats, observed)
                    if d < best_d:
                        best_d, best_t, best_stats = d, t, sim_stats
                rows.append(dict(p=p, R=R, rep=rep, years_to_groups=t_all,
                                 years_to_fit=best_t, distance=best_d,
                                 **{f"sim_{k}": v for k, v in best_stats.items()}))
                done += 1
                if progress:
                    progress(done, total)

    table = pd.DataFrame(rows)
    finite = table[np.isfinite(table["distance"])]
    n_acc = max(1, int(round(cfg.ABC_ACCEPT_FRACTION * len(finite))))
    accepted = finite.nsmallest(n_acc, "distance").reset_index(drop=True)
    return ABCResult(table, accepted, observed)
