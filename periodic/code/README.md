# Programs for "Borel summation of long-wave series for periodic water waves in an explicit range"

Python 3 with numpy and python-flint (scipy and mpmath for some of the checks). The records in `log_iv/` were made with Python 3.13, numpy 2.5.3 and python-flint 0.9.0.

## Part of the proof of Theorem 1

1. `python lemma.py`: the inequalities behind Lemma 5 (some seconds).
2. Covering and gluing (Section 5), about 12 minutes on four cores. For j = 0, 1, 2, 3, in parallel:

       OMP_NUM_THREADS=1 python cover_iv.py 1 j 4 3000 new/T1_j.jsonl
       OMP_NUM_THREADS=1 python cover_iv.py 2 j 4 3000 new/T2_j.jsonl

   Make the folder `new` first. Intervals that are already in an output file are skipped.
3. `python summary_iv.py` reads `log_iv/T*.jsonl` and checks that the intervals cover the whole range without gaps and that all conditions hold. To check your own run, put its files in place of those in `log_iv/`.

`ball.py` is the ball arithmetic, `box_iv.py` treats one box. `box.py`, `box2.py`, `cover.py` and `explore.py` are the floating-point versions; the rigorous programs take from them the approximate solutions, the grid and the formula that combines the bounds of Lemma 5.

## Checks that are not part of the proofs

- `ball_test.py`: random test of the ball arithmetic.
- `borel_check.py T J N eps,eps,...`: Borel sum against direct solution (Section 7), e.g. `python borel_check.py 2 30 60 0.35,0.5`.
- `size.py`: sizes of the waves at the end of the range (table in Section 1).
- `series_run.py T J N digits`, then `stokes.py file.pkl`: series with label (B) and extrapolation of the constant R. The paper used up to J = 60 and N = 700, which takes long; J = 20, N = 60 at T = 2 is quick but has far too few terms for the extrapolation.
- `resonance.py T,T,... n,n,...`: the table of ratios in Section 7, e.g. `python resonance.py 1,2 16,32`.
- `linear_check.py`: norms for the linearised operator in Section 6.4.

After the records were made, the comments and printed texts of the programs were translated into English; the code itself was compared token by token and is unchanged. `log_iv/sha256.txt` lists the files as published.
