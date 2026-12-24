# Programs for "Borel summation of the long-wave series for solitary water waves of height below 0.4 times the depth"

Written by Claude (Anthropic). Not checked by a human expert. See Section 9 of the paper.

Requirements: Python 3.13, numpy, scipy, python-flint (versions and sha256 sums in VERSION.txt). Four cores and about 2.5 hours.

    ./all.sh   # boundary discs (92 + 80), 56 intervals, F_max, large sigma, covering, summary
    ./gap.sh   # Lemma on log sigma <= -25.99, the 70 intervals below -9.25, and their summary

`fine/` and `*.npz` hold candidate data and precomputed inputs. `fine/rb_*.npz` can be made again with `cd fine; python3 resid.py 0 1 ... 25`, and `ins_base.npz` with `SEGH=0.02 SBX=16 INSF=ins_base.npz python3 ins.py -26 8 4 0.0101`.

Both scripts delete the old result files (`res_*.jsonl`, `seg.jsonl`, `seggap.jsonl`) before they start.

| File | Part of the paper | Result |
|---|---|---|
| run_iv.py, jr.py, judge_r.py | Section 5, right region | res_R.jsonl |
| run_iv.py, jl.py, judge_l.py, scal_l.py, j12.py | Section 5, left region | res_L.jsonl |
| cover.py | Section 5, the discs cover the boundary | cover.log |
| upL.py | Section 6.1 (ii) | upL.log |
| segrun.py, seg.py, sumseg.py | Section 6.1 (iii), 56 intervals | seg.jsonl, sumseg.log |
| seggap.py, sumgap.py | Section 6.1 (iii), 70 intervals | seggap.jsonl, sumgap.log |
| insext.py (base problem: ins.py, ins_base.npz) | Section 6.1 (iv) | insext.log |
| finv.py, fineb.py | Section 6.2 | finv.log |
| ball.py, test_ball.py | ball arithmetic and its tests | |

The records of the run used for the paper are in `results/`.
In `res_*.jsonl`, `ok` is the result of the check for one disc and `ratio` the largest ratio G(u)/u.
In `seg*.jsonl`, `Fh` is the upper bound for F on the interval and `interp` the interpolation error in F^2.

The programs for Theorem 14 (`ext.py`, `bigcheck.py`, records in `F2/`) are described in README_mualpha.md.
