# Long-wave series of solitary water waves

Four preprints by KAWABE Reona (independent researcher), December 23, 2026, with the programs that belong to them.

**Status: not peer reviewed, and not yet checked by a human expert.** The work was carried out with Claude (Anthropic), a large language model, which did most of the technical work, including finding the statements and proofs, writing the programs and drafting the text. The author chose the problems and goals and has not checked every step of the proofs. Each paper has a section on this. Reports of errors are very welcome (please open an issue).

## 1. Small solitary water waves are the Borel sums of their divergent long-wave series

[PDF](small-waves/small.pdf) · [TeX](small-waves/small.tex) · [programs](small-waves/code)

The classical long-wave series for the solitary wave, F² = 1 + α − α²/20 − 3α³/70 − …, does not converge. The paper gives a proof that for small amplitude its Borel sum is exactly F² for the solitary wave of the full Euler equations, and determines the growth of the coefficients. The nonvanishing of one constant is proved by a computation in ball arithmetic. Summability is also shown for small internal waves in two layers.

## 2. Denominators in long-wave series of solitary waves, and Fuss–Catalan congruences for water waves

[PDF](denominators/arithmetic.pdf) · [TeX](denominators/arithmetic.tex) · [programs](denominators/code)

Which primes divide the denominators of the rational coefficients in such series, and how often? The paper gives bounds for a general class of equations with a KdV leading balance. For the water-wave series F² = 1 + t/2 + 27t²/160 + … it finds the exact power of 2, shows that 3 never occurs, and shows that leading residues modulo p are given by Fuss–Catalan numbers. A last section, on algebraic differential equations, is conditional; its hypotheses are stated there.

## 3. One Borel integral for all solitary water waves up to and beyond the fastest one

[PDF](all-waves/allwaves.pdf) · [TeX](all-waves/allwaves.tex) · [programs and records](all-waves/code)

Let F be the Froude number, q the speed at the crest divided by the speed at infinity, and z² = 1 − F²q³. The paper gives a computer-assisted proof that the Borel integral of the divergent series F² = 1 + z²/2 + 27z⁴/160 + … equals F² for every wave with 0 < z < 0.995, a range that contains the fastest wave. The same methods give 1.294210977800974787 < F_max < 1.294210977800974811. The proof uses the results of paper 1. Earlier work by others on the maximal Froude number and on uniqueness is cited in the paper.

## 4. Primes in solitary-wave series with a cubic nonlinearity: a Hasse invariant and an oscillator pulled to its mean

[PDF](cubic/cubic.pdf) · [TeX](cubic/cubic.tex) · [programs](cubic/code)

A sequel to paper 2 for waves with leading term sech, as for the modified KdV equation. The bound for the denominators is the same, but the leading residues modulo p no longer all vanish. They are given by a closed system that contains the Hasse invariant of the phase curve. The first p of them are reductions of one of two sequences of rational numbers that do not depend on p, 1, −1, −5/2, −43/8, … and 1, 1, −1/2, 37/8, …, and these belong to an oscillator equation without primes. The example is the β-Fermi–Pasta–Ulam lattice.

## Versions

- 1.4: in paper 4, a reference to closely related work of Kontsevich and Odesskii (arXiv:2009.12159) and of Kontsevich is added. No theorem or proof is changed. Papers 1, 2 and 3 are unchanged.
- 1.3: paper 4 added. Papers 1, 2 and 3 are unchanged.
- 1.2: in paper 1, a sign in an illustrative example in Section 1 is corrected. No theorem or proof is affected.
- 1.1: paper 3 added. In papers 1 and 2 only the references to the companion manuscripts and, in paper 2, the account of the literature search were updated.
- 1.0 (December 23, 2026): papers 1 and 2.

## Running the programs

Python 3 with the packages in `requirements.txt`:

    pip install -r requirements.txt

Paper 1, in `small-waves/code`:

    python r_nonzero.py               # part of the proof (R is not zero); under a minute
    python inner_check.py             # check of coefficients
    python coeffs_exact.py            # check of coefficients
    python two_layer_check.py 1 17    # numerical table; cases 2 18 and 3 17 likewise
    python two_layer_orders.py 1 22   # error against the order; cases 1, 2, 3

Paper 2, in `denominators/code` (checks only; the proofs do not depend on them, apart from the first coefficients named in the text):

    sh run_all.sh 60                  # short version, under a minute
    sh run_all.sh                     # up to n = 229 as in the paper; about 10 to 15 minutes

`denominators.py` also prints lines on the coefficients of powers of S. The paper makes no claim about these, and the bounds do fail there.

Paper 4, in `cubic/code` (checks only; the proofs do not depend on them):

    sh run_all.sh                     # about a minute

Paper 3, in `all-waves/code` (part of the proof; needs Python 3.13, about 2.5 hours on four cores; see the README there):

    ./all.sh
    ./gap.sh

The `.pkl` files in `all-waves/code/fine` are Python pickles. Load pickles only from sources you trust.

## Licenses

Papers: CC BY 4.0. Programs: MIT. See [LICENSE.md](LICENSE.md).
