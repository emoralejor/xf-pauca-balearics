#!/usr/bin/env bash
# Rebuild every figure from the repository root.
#
#   R figures      -> conda environment `rggtree`      (environment.yml)
#   Figure 1 (map) -> conda environment `xf-figure1`   (environment-figure1.yml)
#
# Exits non-zero if any figure fails, listing which.
#
# Not generated here (code not yet in the repository):
#   Figure S1  host plant distribution
#   Figure S4  ClonalFrameML recombination
#   Figure S6  root-to-tip regression
#   Figure S7  date-randomization test
#   Figures S8-S11 come from spread_models/ and need the survey extraction;
#              see spread_models/README.md

set -uo pipefail
cd "$(dirname "$0")"

CONDA_BASE="$(conda info --base)"
PY_FIG1="$CONDA_BASE/envs/xf-figure1/bin/python"
R_ENV="rggtree"

failed=()

run_python() {
  local script="$1"
  echo ">> $script"
  if [ ! -f "$script" ]; then
    echo "   [error] script not found"
    failed+=("$script")
    return
  fi
  if [ ! -x "$PY_FIG1" ]; then
    echo "   [error] environment '$PY_FIG1' not found"
    echo "           create it with: conda env create -f environment-figure1.yml"
    failed+=("$script")
    return
  fi
  "$PY_FIG1" "$script" --outdir figures/ || failed+=("$script")
}

run_r() {
  local script="$1"
  echo ">> $script"
  if [ ! -f "$script" ]; then
    echo "   [error] script not found"
    failed+=("$script")
    return
  fi
  conda run -n "$R_ENV" Rscript "$script" || failed+=("$script")
}

# ---- main figures --------------------------------------------------------
run_python scripts/figure1_study_area.py
run_r      scripts/figure2_pauca_tree.R
run_r      scripts/figure3_tree_fastgear.R
run_r      scripts/figure4_ST53_panel.R
run_r      scripts/figure5_beast_dated.R

# ---- supplementary figures ----------------------------------------------
run_r      scripts/figureS2_midpoint.R
run_r      scripts/figureS3_mag_placement.R
run_r      scripts/figureS5_ST53_tree.R

# ---- report --------------------------------------------------------------
echo
if [ ${#failed[@]} -eq 0 ]; then
  echo "All figures rebuilt in figures/"
else
  echo "FAILED (${#failed[@]}):"
  printf '  %s\n' "${failed[@]}"
  exit 1
fi
