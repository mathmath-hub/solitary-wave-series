#!/bin/sh
# Checks for paper 6. None of them is part of a proof.
set -e
python exact_counterexample.py
python roots_physical.py
python periodic_residue.py
python model_check.py
python lattice_check.py
python capillary_check.py 22
for s in 0 0.5; do
  for e in 0.125 0.15 0.2; do python resonance_check.py $s $e; done
  python resonance_check.py $s 0.25 series
done
python resonance_check.py 1 0.25 series
# In the last line both imaginary parts are zero up to rounding; the printed ratio has no meaning.
