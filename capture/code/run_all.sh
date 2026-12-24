#!/bin/sh
# about four minutes on two cores
python3 capture.py 0.28 0.82 > capture_0.28.log &
python3 capture.py 0.25 0.74 > capture_0.25.log &
wait
python3 two_sides.py 0.28 1.01 800 > a.tmp &
python3 two_sides.py 0.28 1.00 800 > b.tmp &
wait
python3 two_sides.py 0.28 0.99 800 > c.tmp
cat a.tmp b.tmp c.tmp > two_sides.log
rm a.tmp b.tmp c.tmp
cat capture_0.28.log capture_0.25.log two_sides.log
