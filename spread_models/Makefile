SURVEY ?= 45.Mostreig 15_07_2026.xlsx
PY     ?= python

.PHONY: all check test structure abc chapman white multi figures clean

check:
	$(PY) scripts/00_calibration_check.py

test:
	$(PY) -m pytest tests/ -q

structure:
	$(PY) scripts/01_spatial_structure.py --survey "$(SURVEY)" --island Mallorca

abc:
	$(PY) scripts/02_abc_sencelles.py --survey "$(SURVEY)"
	$(PY) scripts/02_abc_sencelles.py --survey "$(SURVEY)" --imperfect-detection
	$(PY) scripts/02_abc_sencelles.py --survey "$(SURVEY)" --seir-check

chapman:
	$(PY) scripts/03_chapman_scan.py --survey "$(SURVEY)" --island Mallorca --years 2008 2024
	$(PY) scripts/03_chapman_scan.py --survey "$(SURVEY)" --island Eivissa --years 1980 2016 --scan-source --replicates 5

white:
	$(PY) scripts/04_white_scan.py --survey "$(SURVEY)" --island Mallorca --growth 2020 --years 2005 2023
	$(PY) scripts/04_white_scan.py --survey "$(SURVEY)" --island Mallorca --growth 2017 --rho 0.0035 --years 2005 2023
	$(PY) scripts/04_white_scan.py --survey "$(SURVEY)" --island Eivissa --growth 2020 --years 1965 2010

multi:
	$(PY) scripts/05_ibiza_multiple_introductions.py --survey "$(SURVEY)" --years 1980 2005

figures:
	$(PY) scripts/06_figures.py --survey "$(SURVEY)"

all: check test structure abc chapman white multi figures

clean:
	rm -rf results figures __pycache__ */__pycache__ .pytest_cache
