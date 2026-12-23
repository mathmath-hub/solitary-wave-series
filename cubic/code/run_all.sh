#!/bin/sh
# Runs all checks (about a minute). Needs Python 3 with python-flint, mpmath and numpy (see requirements.txt).
# These are checks only; the proofs do not depend on them.
set -e
PY=${PYTHON:-python3}
$PY fpu.py 3 16 5,7,11,13,17,19              # lattice, exact: Proposition 1, congruence (8)
$PY hasse_check.py 8 5,7                     # Theorem 2
$PY hasse_check.py 5 11,13
$PY universal_q.py                           # Theorem 3
$PY mean_wave.py                             # Theorem 4 (floating point)
$PY base_curve_modp.py                       # Proposition 6
$PY check_numbers.py                         # table, examples, symmetry (11), Lemma 8
$PY second_residues.py 24                    # second program: Corollary 5, Theorem 2
$PY second_oscillator.py                     # second program: Theorems 3 and 4
