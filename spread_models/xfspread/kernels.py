"""Vector dispersal kernels (Section 2.4).

Short range : Casarin et al. (2023). 2-D diffusion over the adult season, so
              distances are Rayleigh with sigma = 10.5 m (99% < 32 m).
Long range  : Bodino et al. (2021). Weibull(shape 2.5, scale 231.6 m), fitted
              to 50% of the population within 200 m and 98% within 400 m over
              the two-month peak on olive in Apulia.
Mixture     : each transmission uses the long-range kernel with probability p
              and the short-range kernel otherwise.

Both kernels describe vector displacement, not transmission; the true
transmission kernel probably lies between them (see Limitations).
"""
from __future__ import annotations

import numpy as np

from . import config as cfg


def casarin_distances(n: int, rng: np.random.Generator) -> np.ndarray:
    """Rayleigh distances, short-range kernel."""
    return rng.rayleigh(cfg.CASARIN_SIGMA_M, size=n)


def bodino_distances(n: int, rng: np.random.Generator) -> np.ndarray:
    """Weibull distances, long-range kernel."""
    return cfg.BODINO_WEIBULL_SCALE_M * rng.weibull(cfg.BODINO_WEIBULL_SHAPE, size=n)


def mixture_distances(n: int, p_long: float, rng: np.random.Generator) -> np.ndarray:
    """Mixture kernel: long range with probability p_long."""
    if n == 0:
        return np.empty(0)
    use_long = rng.random(n) < p_long
    d = np.empty(n)
    n_long = int(use_long.sum())
    if n_long:
        d[use_long] = bodino_distances(n_long, rng)
    if n - n_long:
        d[~use_long] = casarin_distances(n - n_long, rng)
    return d


def displacements(n: int, p_long: float, rng: np.random.Generator) -> np.ndarray:
    """(n, 2) displacement vectors: kernel distances at uniform random angles."""
    d = mixture_distances(n, p_long, rng)
    theta = rng.uniform(0.0, 2.0 * np.pi, size=n)
    return np.stack([d * np.cos(theta), d * np.sin(theta)], axis=1)


# --------------------------------------------------------------------------
# Quantiles, for reporting and for sanity checks against the published figures
# --------------------------------------------------------------------------
def kernel_quantiles(p_long: float = 0.0, q=(0.5, 0.98, 0.99),
                     n: int = 1_000_000, seed: int = 0) -> dict:
    rng = np.random.default_rng(seed)
    d = mixture_distances(n, p_long, rng)
    return {f"q{int(100 * qi)}": float(np.quantile(d, qi)) for qi in q}
