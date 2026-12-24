#!/bin/sh
# Illustration and checks; the proof does not depend on them. Needs numpy, scipy, sympy. Under a minute.
set -e
python3 check_ab.py | tee check_ab.log
python3 profile_ode.py | tee profile_ode.log
