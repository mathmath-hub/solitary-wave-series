#!/bin/bash
# boundary discs (92 right, 80 left), 56 real intervals, then the maximum, the larger sigma, and the covering
export OPENBLAS_NUM_THREADS=1; cd "$(dirname "$0")"; rm -f res_R.jsonl res_L.jsonl seg.jsonl
for k in 0 1 2 3; do python3 run_iv.py R $k 4 > rR_$k.log 2>&1 & done; wait
for k in 0 1 2 3; do python3 segrun.py $k 4 > sg_$k.log 2>&1 & done; wait
for k in 0 1 2 3; do python3 run_iv.py L $k 4 > rL_$k.log 2>&1 & done; wait
python3 finv.py > finv.log 2>&1 & python3 upL.py 0 1 10000 > upL.log 2>&1 & python3 cover.py > cover.log 2>&1 & wait; python3 sumseg.py > sumseg.log
