#!/bin/sh
# Programs for paper 7. Only part (B) of inequalities.py belongs to a proof.
set -e
mkdir -p log
python inequalities.py > log/inequalities.log
python quadratic_cubic.py > log/quadratic_cubic.log
python quadratic_cubic_zeros.py > log/quadratic_cubic_zeros.log
python cubic_quintic.py > log/cubic_quintic.log
python cubic_quintic_second.py > log/cubic_quintic_second.log
for k in 5.75 6.5 8.75; do python leak.py $k; done > log/leak.log
cat log/*.log
