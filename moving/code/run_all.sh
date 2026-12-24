#!/bin/sh
# numerical illustrations; under a minute
python3 moving.py > moving.log
python3 moving_second_program.py > moving_second_program.log
python3 quartic_septic.py 0.1 > quartic_septic_0.1.log &
python3 quartic_septic.py -0.1 > quartic_septic_-0.1.log &
wait
cat *.log
