"""All fixed parameters of the analyses, in one place.

Every value here is either (i) taken from a published source, cited in the
comment, or (ii) an assumption of this work, flagged as ASSUMPTION.
"""
from dataclasses import dataclass, field

# --------------------------------------------------------------------------
# Survey data
# --------------------------------------------------------------------------
SURVEY_FILE = "45.Mostreig 15_07_2026.xlsx"   # official extraction, 15 July 2026
CRS = "EPSG:25831"                            # ETRS89 / UTM zone 31N (ASSUMPTION)
FIRST_DETECTION_MALLORCA = 2024               # first ST53 positive, Sencelles
SURVEY_YEARS = (2016, 2026)

# Column names are resolved case/accent-insensitively; see data_io.COLUMN_ALIASES.

# --------------------------------------------------------------------------
# Spatial structure (Section 2.2)
# --------------------------------------------------------------------------
CLUSTER_THRESHOLD_M = 150.0      # single-linkage threshold = max single short-range step
MINIMAX_GRID_M = 10.0            # resolution of the minimax source search
GROUP_REACHED_RADIUS_M = 20.0    # a group counts as reached within this distance
ISOLATED_POSITIVE_EXCLUDED = True  # the SW positive 1.15 km from any group

# --------------------------------------------------------------------------
# Vector dispersal kernels (Section 2.4)
# --------------------------------------------------------------------------
# Short range: Casarin et al. (2023). 2-D diffusion, Rayleigh distances.
CASARIN_SIGMA_M = 10.5           # 99% of seasonal displacements < 32 m
# Long range: Bodino et al. (2021). Weibull fitted to 50% < 200 m, 98% < 400 m.
BODINO_WEIBULL_SHAPE = 2.5
BODINO_WEIBULL_SCALE_M = 231.6

HOST_CELL_M = 7.0                # one host per 7 x 7 m cell  (~200 hosts/ha)

# --------------------------------------------------------------------------
# ABC fit of the mixture kernel (Section 2.5)
# --------------------------------------------------------------------------
ABC_P_GRID = (0.0, 0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1.0)
ABC_R_GRID = (1.5, 3.0, 6.0)
ABC_REPLICATES = 15
ABC_ACCEPT_FRACTION = 0.15
ABC_MAX_YEARS = 60

# Observed summary statistics (recomputed by scripts/01_spatial_structure.py;
# the values below are the ones obtained from the 15 July 2026 extraction)
OBS_SUMMARY = {
    "prev_within_500m": 0.131,
    "frac_cells_positive": 0.495,
    "mean_prev_in_positive_cells": 0.243,
    "positives_0_5_to_5km": 0,
}
SUMMARY_CELL_M = 50.0            # 50 x 50 m cells for stats 2 and 3
OUTER_RING_KM = (0.5, 5.0)       # ring used for statistic 4
OUTER_RING_SCALE = 20.0          # denominator of the 4th term of the distance

# Imperfect-detection scenario
DETECTION_SENSITIVITY = 0.60
DETECTION_LATENCY_YEARS = 1

# --------------------------------------------------------------------------
# Host SEIR parameters, Gimenez-Romero et al. (2023) (Section 2.6)
# --------------------------------------------------------------------------
GR_LATENCY_YEARS_MEAN = 1.24     # realised as 1 yr (p=0.76) or 2 yr (p=0.24)
GR_LATENCY_P1 = 0.76
GR_INFECTIOUS_MEAN = 3.61
GR_INFECTIOUS_SD = 0.8
GR_R0_MEDIAN = 21.0              # -> 5.8 transmissions/host/year
GR_R0_MEAN = 33.0                # -> 9.2 transmissions/host/year

# --------------------------------------------------------------------------
# Chapman et al. (2025) landscape model - MAIN MODEL (Section 2.3)
# --------------------------------------------------------------------------
@dataclass(frozen=True)
class ChapmanPriors:
    """Posterior / prior summaries published by Chapman et al. (2025)."""
    m_short_median_km: float = 0.317
    m_short_ci_km: tuple = (0.146, 0.606)
    m_long_median_km: float = 6.376
    m_long_ci_km: tuple = (4.990, 10.881)
    beta_mean: float = 19.60
    beta_sd: float = 2.91
    TA_mean: float = 1.176        # years, S -> IA -> IS
    TA_sd: float = 0.052
    TD_mean: float = 1.331        # years, IS -> ID after the fixed delay
    TD_sd: float = 0.134
    tau_desiccation_delay_y: int = 3
    L: float = 1e-6               # weight of the long-distance component
    bD_range: tuple = (0.0, 1.0)  # relative infectivity of desiccated trees

CHAPMAN = ChapmanPriors()
CHAPMAN_CELL_M = 200.0
CHAPMAN_TREES_PER_FULL_CELL = 364.0   # N = 364 * Omega
OMEGA_BALEARIC = 0.25                 # ASSUMPTION: no host map available
OMEGA_BUFFER_M = 1000.0               # host cells = land within 1 km of a sample
APULIA_INTRODUCTION_YEAR = 2003       # Chapman et al. (2025), 95% CI 2000-2009
APULIA_SPREAD_KM_PER_YEAR = (5.7, 7.2)  # with / without containment

# --------------------------------------------------------------------------
# White et al. cell model (Section 2.8)
# --------------------------------------------------------------------------
WHITE_CELL_M = 1000.0
WHITE_SHORT_BETA_M = 100.0        # 2-D exponential kernel
WHITE_NEIGHBOUR_FLOW = 0.054      # fraction passed to each orthogonal neighbour
WHITE_LONG_SD_M = 20000.0         # 2-D Gaussian long-distance kernel
WHITE_DISPERSERS = (1, 5)
WHITE_RHO_2017 = 0.0035           # calibrated to the Apulian extent
# White et al. (2020) plot-level progression: about 50% of trees infected four
# years after onset and close to 100% by years 5-6.
# NOTE: the nominal rate r = 1.48 /yr quoted for the plot fit is defined on a
# larger initial inoculum than one tree in 20,000; starting from that seed it
# reaches only ~2% after four years. The curve is therefore anchored on the
# observable (t50 below) and r is solved from the seed, so that the simulated
# within-cell progression matches the published figure. Set WHITE_LOGISTIC_R
# to a number to override and use that rate directly.
WHITE_LOGISTIC_R = None           # None -> solve from WHITE_LOGISTIC_SEED and t50
WHITE_LOGISTIC_R_NOMINAL = 1.48   # rate quoted for the plot-level fit
WHITE_LOGISTIC_T50_YEARS = 4.0
WHITE_LOGISTIC_SEED = 1.0 / 20000.0
WHITE_GOMPERTZ_2017_YEARS_TO_97PCT = 2.0

# --------------------------------------------------------------------------
# Multiple-introduction scenario, Ibiza (Section 2.7)
# --------------------------------------------------------------------------
MULTI_CLUSTER_KM = 1.0
MULTI_N_GRID = (5, 10, 21, 40, 71)
MULTI_PLANTING_WINDOW_Y = 10
MULTI_LOCAL_GROWTH_M_PER_Y = 130.0   # 99th pct of SEIR infection distances
MULTI_JUMP_MEAN_M = 5000.0
MULTI_JUMP_SD_M = 1000.0
MULTI_JUMPS_PER_YEAR = 0.5

# --------------------------------------------------------------------------
# Sample-level likelihood (Section 2.9)
# --------------------------------------------------------------------------
EPS_OUTSIDE = 0.005               # P(positive) outside the simulated infected area
LOGLIK_WITHIN = 10.0              # years kept: best logL - 10
IBIZA_SOURCE_GRID_M = 4000.0
SCAN_REPLICATES = 15

RANDOM_SEED = 20261125
