# The variables mu and alpha (Theorem 13 of paper 3)

Written by Claude (Anthropic). Not checked by a human expert. Uses the files already in this folder.

    for k in 0 1 2 3; do python3 ext.py R $k 4 & done; wait
    python3 ext.py L 0 1 24,25,26,...,78,90,91,92   # discs of the left region that meet the circle (90-92: smaller discs inside disc 24); split into four lists, about 20 minutes
    for k in 0 1 2 3; do python3 bigcheck.py $k 4 & done; wait

`ext.py` runs the check of Section 5 again on the given discs and stores enclosures of F^2 in `F2/`.
`bigcheck.py` proves the inequalities (7) and (8) on the part abs(z) >= 0.235 of the circle; the part abs(z) <= 0.236 is in `small-waves/code/smallfinal.py`.
The `.pkl` files are Python pickles. Load pickles only from sources you trust.
