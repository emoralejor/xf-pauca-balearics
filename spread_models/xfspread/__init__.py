"""
xfspread - Spatially explicit spread models used to date the introduction of
Xylella fastidiosa subsp. pauca ST53 (Mallorca) and ST80 (Ibiza).

Modules
-------
config      : all fixed parameters in one place
data_io     : reading and classifying the official survey records
spatial     : clustering of positives, MST gaps, minimax source
kernels     : vector dispersal kernels (Casarin, Bodino, mixture)
branching   : individual-based branching / SEIR spread on a host lattice
abc         : rejection-ABC fit of the mixture kernel (Sencelles)
chapman     : landscape model of Chapman et al. (2025) - main model
white       : cell-based model of White et al. (2017, 2020)
multi_intro : multiple-introduction scenario for Ibiza
likelihood  : sample-level likelihood used by the island-wide scans
figures     : figures 1-4
"""

__version__ = "1.0.0"
