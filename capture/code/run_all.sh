#!/bin/sh
# about two minutes on two cores
python3 capture.py 0.28 0.82 > capture_0.28.log &
python3 capture.py 0.25 0.74 > capture_0.25.log &
wait
cat capture_0.28.log capture_0.25.log
