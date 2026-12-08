"""Smoke tests on synthetic data: every model runs end to end without the
official survey file, so a reviewer can check the code before asking for the
data.

    python -m pytest tests/ -q
"""
from __future__ import annotations

import numpy as np
import pytest

from xfspread import chapman, config as cfg, multi_intro, white
from xfspread.abc import abc_distance, run_abc
from xfspread.branching import simulate_branching, simulate_seir
from xfspread.kernels import kernel_quantiles, mixture_distances
from xfspread.likelihood import fit_q, loglik, scan_summary
from xfspread.spatial import (group_summary, minimax_source, mst_gaps,
                              single_linkage_groups, summary_statistics)


@pytest.fixture
def synthetic():
    """Three groups of positives with negatives around them."""
    rng = np.random.default_rng(0)
    centres = np.array([[0.0, 0.0], [400.0, 100.0], [150.0, 500.0]])
    pos = np.vstack([c + rng.normal(0, 30, (40, 2)) for c in centres])
    neg = rng.uniform(-1500, 2000, (800, 2))
    return pos, neg


# --------------------------------------------------------------------------
def test_kernel_quantiles_match_published_values():
    short = kernel_quantiles(p_long=0.0, q=(0.99,), n=200_000)
    assert 28 < short["q99"] < 36          # Casarin: 99% within ~32 m
    long = kernel_quantiles(p_long=1.0, q=(0.5, 0.98), n=200_000)
    assert 170 < long["q50"] < 220         # Bodino: 50% within 200 m
    assert 350 < long["q98"] < 440         # 98% within 400 m


def test_mixture_weight():
    rng = np.random.default_rng(1)
    d0 = mixture_distances(50_000, 0.0, rng)
    d1 = mixture_distances(50_000, 1.0, rng)
    assert d1.mean() > 10 * d0.mean()


# --------------------------------------------------------------------------
def test_spatial_structure(synthetic):
    pos, neg = synthetic
    labels = single_linkage_groups(pos, 150.0)
    assert len(np.unique(labels)) == 3
    gaps, _ = mst_gaps(pos, 150.0)
    assert len(gaps) == 2
    groups = group_summary(pos, labels)
    src, worst = minimax_source(groups, grid_m=20.0)
    assert worst < 400
    stats = summary_statistics(pos, neg)
    assert 0 <= stats["prev_within_500m"] <= 1


# --------------------------------------------------------------------------
def test_branching_and_seir_grow():
    rng = np.random.default_rng(2)
    states = simulate_branching(np.zeros(2), R=3.0, p_long=1.0,
                                n_years=8, rng=rng)
    assert len(states[-1]) > len(states[0])
    seir = simulate_seir(np.zeros(2), R0=21.0, p_long=1.0, n_years=8, rng=rng)
    assert len(seir[-1]) > 1
    # the front advances at a plausible rate (order 100 m/yr with this kernel)
    radius = seir[-1].radius_from(np.zeros(2))
    assert 100 < radius < 20_000


# --------------------------------------------------------------------------
def test_abc_runs_small(synthetic):
    pos, neg = synthetic
    labels = single_linkage_groups(pos, 150.0)
    groups = group_summary(pos, labels)
    res = run_abc(np.array([180.0, 200.0]), groups, np.vstack([pos, neg]),
                  p_grid=(0.1, 1.0), R_grid=(3.0,), replicates=2,
                  max_years=12, seed=3)
    assert len(res.table) == 4
    assert len(res.accepted) >= 1
    s = res.date_summary()
    assert 1990 < s["introduction_median"] <= cfg.FIRST_DETECTION_MALLORCA


def test_abc_distance_is_zero_at_the_observations():
    obs = dict(cfg.OBS_SUMMARY)
    assert abc_distance(obs, obs) == pytest.approx(0.0)


# --------------------------------------------------------------------------
def test_chapman_runs_and_spreads():
    rng = np.random.default_rng(4)
    N = np.full((60, 60), cfg.CHAPMAN_TREES_PER_FULL_CELL * cfg.OMEGA_BALEARIC)
    land = chapman.Landscape(N, 0.0, 0.0)
    states, params = chapman.simulate(land, np.array([6000.0, 6000.0]),
                                      n_years=12, rng=rng)
    assert states[-1]["infected"].sum() > states[0]["infected"].sum()
    assert 0 < params["b_D"] < 1
    # trees are conserved
    tot = (states[-1]["S"] + states[-1]["IA"] + states[-1]["IS"]
           + states[-1]["ID"])
    assert np.allclose(tot, N, atol=1.0)


@pytest.mark.slow
def test_chapman_reproduces_apulian_spread_rate():
    """The default kernel normalisation must put the front within reach of the
    5.7-7.2 km/yr published for Apulia; the alternative must not."""
    peak = chapman.apulia_check(n_years=10, seed=0, normalisation="unit_peak")
    assert 3.0 < peak["front_km_per_year"] < 9.0
    assert 1000 < peak["area_km2"] < 6000
    assert not peak["hit_boundary"]
    unit = chapman.apulia_check(n_years=10, seed=0, normalisation="unit_sum")
    assert unit["area_km2"] < 0.1 * peak["area_km2"]


def test_chapman_parameter_draws_match_published_medians():
    rng = np.random.default_rng(5)
    draws = [chapman.draw_parameters(rng) for _ in range(2000)]
    m_short = np.median([d["m_short_m"] for d in draws]) / 1000
    m_long = np.median([d["m_long_m"] for d in draws]) / 1000
    assert m_short == pytest.approx(cfg.CHAPMAN.m_short_median_km, rel=0.1)
    assert m_long == pytest.approx(cfg.CHAPMAN.m_long_median_km, rel=0.1)


# --------------------------------------------------------------------------
def test_white_growth_curves():
    y = np.array([cfg.WHITE_LOGISTIC_SEED])
    for _ in range(4):
        y = white.logistic_growth(y)
    assert 0.4 < y[0] < 0.6          # ~50% infected after four years (2020)
    for _ in range(2):
        y = white.logistic_growth(y)
    assert y[0] > 0.95               # close to 100% by years 5-6
    y = np.array([cfg.WHITE_LOGISTIC_SEED])
    for _ in range(2):
        y = white.gompertz_growth(y)
    assert y[0] > 0.9                # ~97% after two years (2017)


def test_white_simulate():
    rng = np.random.default_rng(6)
    mask = np.ones((40, 40))
    states = white.simulate(mask, (20, 20), 10, rng, growth="2020", rho=0.0)
    assert white.occupied_area_km2(states[-1]["y"]) > 1


# --------------------------------------------------------------------------
def test_multi_intro(synthetic):
    pos, _ = synthetic
    rng = np.random.default_rng(7)
    seeds = multi_intro.seed_locations(pos, 3, cluster_m=150.0)
    assert len(seeds) == 3
    states = multi_intro.simulate(seeds, 1990, 20, rng,
                                  land_test=lambda xy: np.ones(len(xy), bool))
    last = states[-1]
    assert last["radii_m"].max() > 0
    m = multi_intro.infected_mask(pos, last["centres"], last["radii_m"])
    assert m.any()


# --------------------------------------------------------------------------
def test_likelihood_and_scan():
    rng = np.random.default_rng(8)
    w = np.r_[np.ones(500), np.zeros(500)]
    obs = np.r_[rng.random(500) < 0.13, rng.random(500) < 0.005]
    q, ll = fit_q(obs, w)
    assert 0.08 < q < 0.20
    assert ll < 0
    assert loglik(obs, w, q) == pytest.approx(ll, rel=1e-6)

    recs = [{"year": y, "loglik": -abs(y - 2015) * 5.0} for y in range(2008, 2024)]
    s = scan_summary(recs, within=10.0)
    assert s["best"] == 2015
    assert s["range"] == (2013, 2017)
