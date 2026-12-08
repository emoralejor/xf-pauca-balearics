"""Sample-level likelihood for the island-wide analyses (Section 2.9).

Each sample is assigned the year in its sample code and the simulated infection
state of its location in that year. The probability of a positive is q inside
the simulated infected area (or q * prevalence in the cell models) and
eps = 0.005 outside; q is estimated by maximum likelihood.

The year of introduction (and, for Ibiza, the source on a 2-4 km grid) is
scanned with 3-15 stochastic replicates per combination. We report the years
whose best log-likelihood lies within 10 units of the maximum.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import minimize_scalar


def loglik(observed_positive: np.ndarray,
           p_inside: np.ndarray,
           q: float,
           eps: float = 0.005) -> float:
    """Log-likelihood of the observed results given per-sample infection weight.

    p_inside[k] in [0, 1] is the simulated infection weight at sample k:
    1 inside the infected area in a presence/absence model, or the simulated
    prevalence in the cell models.
    """
    p = np.clip(q * p_inside + eps * (1.0 - np.clip(p_inside, 0, 1)), 1e-12, 1 - 1e-12)
    y = observed_positive.astype(bool)
    return float(np.sum(np.log(p[y])) + np.sum(np.log1p(-p[~y])))


def fit_q(observed_positive: np.ndarray,
          p_inside: np.ndarray,
          eps: float = 0.005,
          bounds=(1e-4, 0.95)) -> tuple[float, float]:
    """Maximum-likelihood detection probability inside the infected area."""
    f = lambda q: -loglik(observed_positive, p_inside, q, eps)
    res = minimize_scalar(f, bounds=bounds, method="bounded")
    return float(res.x), float(-res.fun)


def scan_summary(records: list[dict], key: str = "year",
                 within: float = 10.0) -> dict:
    """Best value of `key` and the set of values within `within` log-lik units.

    `records` is a list of dicts with at least `key` and "loglik"; several
    replicates per value are reduced by their maximum.
    """
    best_by_value: dict = {}
    for r in records:
        v = r[key]
        best_by_value[v] = max(best_by_value.get(v, -np.inf), r["loglik"])
    if not best_by_value:
        return {}
    best_value = max(best_by_value, key=best_by_value.get)
    best_ll = best_by_value[best_value]
    compatible = sorted(v for v, ll in best_by_value.items()
                        if ll >= best_ll - within)
    return {
        "best": best_value,
        "best_loglik": best_ll,
        "compatible": compatible,
        "range": (min(compatible), max(compatible)) if compatible else None,
        "profile": dict(sorted(best_by_value.items())),
    }
