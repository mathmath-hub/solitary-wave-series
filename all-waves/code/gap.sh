#!/bin/bash
# small sigma: the insertion lemma (log sigma <= -25.99) and the 70 intervals
export OPENBLAS_NUM_THREADS=1; cd "$(dirname "$0")"; rm -f seggap.jsonl
SEGH=0.02 python3 insext.py ins_base.npz > insext.log 2>&1 &
for k in 0 1 2 3; do python3 seggap.py $k 4 > gp_$k.log 2>&1 & done; wait
python3 sumgap.py > sumgap.log
