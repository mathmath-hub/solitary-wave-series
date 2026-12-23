#!/bin/sh
# Runs all checks. Needs Python 3 with python-flint and mpmath (see requirements.txt).
# Usage: sh run_all.sh [N]    N = number of coefficients (default 229, as in the paper)
set -e
N=${1:-229}
PY=${PYTHON:-python3}
$PY series1.py $((N+1))
$PY series1_t.py
$PY series2.py "$N"
$PY denominators.py "$N"
$PY fuss_catalan.py
$PY flow_force.py "G$N.pkl" 60
$PY babenko.py
for a in "5 12 1" "5 12 2" "7 12 1" "7 12 2" "11 12 1"; do $PY phase_curve.py $a; done
$PY var_check.py
$PY curve_check.py
$PY padic_wave.py
