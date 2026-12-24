#!/bin/sh
# Checks only; the proofs do not depend on them. A few minutes in total.
set -e
mkdir -p log
python3 positive_form.py | tee log/positive_form.log
python3 stokes_B.py | tee log/stokes_B.log
python3 table.py | tee log/table.log
