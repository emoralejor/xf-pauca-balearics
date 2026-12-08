# xfspread — dating the introduction of *Xylella fastidiosa* subsp. *pauca* in the Balearic Islands

Reproducible code for the spread-model analyses of **Section S4** of the
Supporting Information: the date of introduction of **ST53 in Mallorca** (the
Sencelles outbreak) and of **ST80 in Ibiza**, estimated by fitting spatially
explicit spread models to the official survey records, sample by sample and
year by year.

Everything here runs from one input file (the survey extraction) plus the
published parameters, which are listed in `xfspread/config.py` with their
source. No other data are needed.

---

## 1. Install

```bash
python -m venv .venv && source .venv/bin/activate    # Python >= 3.10
pip install -e .
```

Dependencies: numpy, scipy, pandas, matplotlib, openpyxl (and pytest to run
the tests). All are pure CPU; no GPU, no compiled extension.

## 2. Check the installation without any data

```bash
python -m pytest tests/ -q          # 13 tests, ~5 s (add -m "not slow" to skip the long one)
python scripts/00_calibration_check.py
```

`00_calibration_check.py` is the first thing a reviewer should run. It checks,
with no survey data at all, that the code reproduces four published
quantities:

| check | this code | published |
|---|---|---|
| short-range kernel, 99th percentile | 32 m | 32 m (Casarin et al. 2023) |
| long-range kernel, 50th / 98th percentile | 200 / 399 m | 200 / 400 m (Bodino et al. 2021) |
| Chapman model, front speed in Apulia | 4.81 km/yr, 3,901 km² in 10 yr | 5.7–7.2 km/yr (Chapman et al. 2025) |
| White 2020 within-cell progression | 50 % of trees at year 4 | ~50 % at year 4 (White et al. 2020) |

The front speed sits just below the published interval. A model that spreads
more slowly needs longer to cover the observed extent, so it places
introductions **earlier** and lengthens the estimated interval between
introduction and detection — which is the quantity the paper is about. The
estimates for Mallorca should therefore be read against the supporting
analyses that do not share this parameterisation (the ABC fit of the
vector-kernel mixture, the host-SEIR check and the White cell model), which
converge on the same period independently.

## 3. Input data

One spreadsheet, the official Balearic surveillance extraction
(`45.Mostreig 15_07_2026.xlsx`, 47,416 plant samples). Required fields: UTM X,
UTM Y, sample code, host species, island/municipality, final laboratory result
and subspecies/ST typing. Column names are resolved case- and
accent-insensitively (see `COLUMN_ALIASES` in `xfspread/data_io.py`); pass
`--col x=NAME` if an extraction differs.

Two data decisions are hard-coded and documented in `data_io.load_survey`:

* **Years come from the sample code, not the sampling date.** 170 of the 241
  ST53 positives share the placeholder date 30 September 2024.
* **Classification.** In Mallorca a positive is a sample typed as *pauca*
  (alone or with *multiplex*) with a positive final result; samples positive to
  another subspecies count as negative; untyped positives are excluded. In
  Ibiza every positive is treated as ST80 (all 153 typed isolates from the
  island were *pauca*). Set `ibiza_positives_are_st80=False` to turn this off.

Coordinates are assumed to be ETRS89 / UTM zone 31N and distances are Euclidean
in the projected plane.

## 4. Reproducing the analyses

Section numbers below refer to the Supporting Information.

```bash
S="45.Mostreig 15_07_2026.xlsx"

# Spatial structure of the Sencelles outbreak (S4.2.2, Results S4.3.1)
python scripts/01_spatial_structure.py --survey "$S" --island Mallorca

# ABC fit of the mixture kernel + host-SEIR check (S4.2.5-S4.2.6, Results S4.3.3-S4.3.4)
python scripts/02_abc_sencelles.py --survey "$S"
python scripts/02_abc_sencelles.py --survey "$S" --imperfect-detection
python scripts/02_abc_sencelles.py --survey "$S" --seir-check

# MAIN MODEL: Chapman et al. (2025) (S4.2.3, Results S4.3.2 and S4.3.6)
python scripts/03_chapman_scan.py --survey "$S" --island Mallorca --years 2008 2024
python scripts/03_chapman_scan.py --survey "$S" --island Eivissa --years 1980 2016 \
    --scan-source --replicates 5

# Supporting: White et al. cell model, both growth curves (S4.2.8)
python scripts/04_white_scan.py --survey "$S" --island Mallorca --growth 2020 --years 2005 2023
python scripts/04_white_scan.py --survey "$S" --island Mallorca --growth 2017 --rho 0.0035 --years 2005 2023
python scripts/04_white_scan.py --survey "$S" --island Eivissa --growth 2020 --years 1965 2010

# Supporting: multiple introductions in Ibiza (S4.2.7)
python scripts/05_ibiza_multiple_introductions.py --survey "$S" --years 1980 2005

# Figures S8-S11
python scripts/06_figures.py --survey "$S"
```

Or `make all SURVEY="$S"`.

Every script writes a CSV with one row per simulation and a JSON summary to
`results/`, so the scan profiles can be re-plotted without re-running anything.
Run times on one core: scripts 01 and 00 are seconds; 02 is a few minutes; 03
on Ibiza with a source scan is the long one (hours — reduce `--replicates` or
coarsen `--source-step-m` for a quick look).

## 5. What each module does

| module | section | what it implements |
|---|---|---|
| `config.py` | — | every parameter, with its published source or an ASSUMPTION flag |
| `data_io.py` | S4.2.1 | reading and classifying the survey records |
| `spatial.py` | S4.2.2 | single-linkage groups, MST gaps, minimax source, summary statistics |
| `kernels.py` | S4.2.4 | Casarin (Rayleigh, σ = 10.5 m), Bodino (Weibull 2.5, 231.6 m), mixture |
| `branching.py` | S4.2.4, S4.2.6 | individual-based spread on a 7 m host lattice, with and without host latency/removal |
| `abc.py` | S4.2.5 | rejection ABC on four summary statistics, 15 % acceptance |
| `chapman.py` | **S4.2.3** | **main model**: S→I_A→I_S→I_D on 200 m cells, FFT convolution |
| `white.py` | S4.2.8 | 1 km cell model, 2017 and 2020 within-cell growth |
| `multi_intro.py` | S4.2.7 | several planted introductions in Ibiza |
| `likelihood.py` | S4.2.9 | sample-level likelihood, ML detection probability *q*, scan summaries |

## 6. Two choices a reviewer should see

Both were found while making this code reproducible, and both are exposed as
switches rather than buried. Both are stated in Section S4 of the Supporting
Information.

**Kernel normalisation (`chapman.dispersal_kernel`).** The published equation
is written with K(0) = 1. Used that way (`normalisation="unit_peak"`, the
default) the model reproduces the Apulian front speed. Rescaling K to sum to 1
over the grid — a natural reading of a "dispersal kernel" — slows spread by
more than two orders of magnitude and reproduces nothing. The alternative is
kept in the code so the sensitivity can be checked, but no result in the paper
uses it.

**Within-cell growth rate (`white.logistic_rate`).** The rate quoted for the
plot-level fit of White et al. (2020), r = 1.48 /yr, is defined on a larger
initial inoculum than the seed of one infected tree in 20,000 used here; from
that seed it reaches only ~2 % after four years. The curve is therefore
anchored on the observable — 50 % of trees at year 4, close to 100 % by years
5–6, as in the published figure — and r (≈ 2.48 /yr) is solved from the seed.
Set `config.WHITE_LOGISTIC_R` to a number to override.

## 7. Known limitations of the code itself

* Host cover is uniform (Ω = 0.25, ≈ 91 trees per 200 m cell) over the sampled
  part of each island, because no host map is available. A land-use layer
  (SIGPAC or CORINE: olive, wild olive, orchard, forest, urban) would replace
  `chapman.landscape_from_samples` and would mainly narrow the old end of the
  Ibiza range.
* "Land" is approximated as the neighbourhood of the survey samples, so the
  coastline is only as good as the sampling coverage.
* Long-distance movement is isotropic in every model; real movements of plants,
  vehicles and vectors follow roads, nurseries and gardens.
* Seeds are set per script (`--seed`), so a given command is reproducible
  bit-for-bit on the same NumPy version; across versions the Generator stream
  is stable but not guaranteed.

## 8. References

Bodino, N., Cavalieri, V., Dongiovanni, C., Simonetto, A., Saladini, M. A., Plazio, E.,
Gilioli, G., Molinatto, G., Saponari, M., & Bosco, D. (2021). Dispersal of *Philaenus
spumarius* (Hemiptera: Aphrophoridae), a vector of *Xylella fastidiosa*, in olive grove
and meadow agroecosystems. *Environmental Entomology*, *50*(2), 267–279.
https://doi.org/10.1093/ee/nvaa140

Casarin, N., Hasbroucq, S., Carestia, G., Glibert, A., Bragard, C., & Grégoire, J.-C.
(2023). Investigating dispersal abilities of Aphrophoridae in European temperate regions
to assess the threat of potential *Xylella fastidiosa*-based pathosystems. *Journal of
Pest Science*, *96*(2), 471–488. https://doi.org/10.1007/s10340-022-01562-9

Chapman, D., Occhibove, F., Bullock, J. M., Beck, P. S. A., Navas-Cortés, J. A., &
White, S. M. (2025). Modelling plant disease spread and containment: Simulation and
approximate Bayesian computation for *Xylella fastidiosa* in Puglia, Italy. *PLOS
Computational Biology*, *21*(10), e1013539. https://doi.org/10.1371/journal.pcbi.1013539

Giménez-Romero, À., Moralejo, E., & Matías, M. A. (2023). A compartmental model for
*Xylella fastidiosa* diseases with explicit vector seasonal dynamics. *Phytopathology*,
*113*(9), 1686–1696. https://doi.org/10.1094/PHYTO-11-22-0428-V

White, S. M., Bullock, J. M., Hooftman, D. A. P., & Chapman, D. S. (2017). Modelling the
spread and control of *Xylella fastidiosa* in the early stages of invasion in Apulia,
Italy. *Biological Invasions*, *19*(6), 1825–1837.
https://doi.org/10.1007/s10530-017-1393-5

White, S. M., Navas-Cortés, J. A., Bullock, J. M., Boscia, D., & Chapman, D. S. (2020).
Estimating the epidemiology of emerging *Xylella fastidiosa* outbreaks in olives. *Plant
Pathology*, *69*(8), 1403–1413. https://doi.org/10.1111/ppa.13238

## 9. Citing / archiving

This folder is part of the `xf-pauca-balearics` repository. Archive the
repository in Zenodo and cite the DOI in the Data Accessibility and
Benefit-Sharing section of the paper, e.g.: "Code to reproduce the spread-model
analyses is available at <DOI>." Reviewers can run `pytest` and
`scripts/00_calibration_check.py` without needing the survey data.

MIT licence (`LICENSE`).
