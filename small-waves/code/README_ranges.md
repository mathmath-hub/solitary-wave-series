# Explicit ranges (Section 6 of paper 1)

Written by Claude (Anthropic). Not checked by a human expert. Needs python-flint and numpy. `ball.py` is the same file as in `all-waves/code`.

    for k in 0 1; do NN=2000 python3 smallcert.py A $k 2 > A$k.log & done; wait; cat A0.log A1.log > records/sA.log   # about 3 minutes
    for k in 0 1; do NN=2000 python3 smallcert.py B $k 2 > B$k.log & done; wait; cat B0.log B1.log > records/sB.log   # about 1 minute
    python3 smallfinal.py      # Proposition 7 and the ranges of Theorem 1; also the part |z| <= 0.236 of paper 3, Theorem 13
    python3 signs.py 80        # signs of the coefficients up to n = 80

| File | Content |
|---|---|
| ser.py | exact polynomials S_n of the formal solution |
| resid.py | the constant C_r (residual of the partial sum) |
| smallcert.py | the number q: columns with abs(k) <= 10, on 68 + 21 squares |
| smallfinal.py | q including abs(k) > 10, Q, C_r, the contraction, and the ranges |
| signs.py | exact coefficients sigma_n, f_n (a computation, not a proof about the signs for all n) |

`records/` holds the output of the run used for the paper.
