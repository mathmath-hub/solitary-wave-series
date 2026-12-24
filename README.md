# Long-wave series of solitary water waves

Fourteen preprints by KAWABE Reona (independent researcher), December 23 and 24, 2026, with the programs that belong to them.

**Status: not peer reviewed, and not yet checked by a human expert.** The work was carried out with Claude (Anthropic), a large language model, which did most of the technical work, including finding the statements and proofs, writing the programs and drafting the text. The author chose the problems and goals and has not checked every step of the proofs. Each paper has a section on this. Reports of errors are very welcome (please open an issue).

**What changed in version 1.18.** All papers were reviewed for restrictions, variables and names that had been chosen by us and not by the subject. Hypotheses and results are now stated in standard terms, some titles are new, and some claims are weaker than before:

- Papers 3 and 13 no longer claim one formula for all solitary waves up to the fastest one. That range depended on the choice of the variable. The formula is now stated for heights below 0.4 times the depth and for decay rates below 1; the fastest wave is not covered.
- Papers 5 and 13 no longer say that the constant in the growth law is the same for all periodic waves. It depends on which quantity is held fixed.
- Papers 2, 4 and 14 now assume denominators of factorial type, and say that the Fuss–Catalan numbers and the powers of 2 belong to the expansion in Nekrasov's parameter and not to the one in the wave height.

This review was done with the same AI system, not by a human expert. Theorem numbers in some papers have changed.

**Where to start.** Papers 12, 13 and 14 unify the others. Paper 12 covers papers 7 to 11 and part of paper 6, paper 13 covers papers 1, 3 and 5, part of paper 6 and the part of paper 8 on series, paper 14 covers papers 2 and 4. The shorter papers remain as a record, for the programs and for details.

## Main papers

### Paper 12: Embedded solitons and radiation damping in a cubic–quintic Schrödinger equation with weak fourth-order dispersion

[PDF](leaking-waves/leaking.pdf) · [TeX](leaking-waves/leaking.tex)

The equation is iψ_t + ψ_xx + γψ_xxxx + |ψ|²ψ − g|ψ|⁴ψ = 0 with small γ > 0. For frequencies in a compact interval with 0 < gω ≤ 1/10 the paper proves: (A) the frequencies of the embedded solitons (localised standing waves in spite of a resonance) form a finite sequence with gaps of order √γ; (B) for each of them there is at least one solution that radiates at all times and converges locally to it, with a frequency difference that decreases like 1/t; (C) for every frequency between two consecutive ones, except for an interval of length δ√γ (δ > 0 fixed) at the upper end, there is at least one such solution that starts with this frequency and descends to the next lower embedded soliton. At the start it is close to the pulse on bounded intervals; in L² it differs from it by a small amount of radiation emitted earlier. (D) treats the static question for equations of KdV type and for equations with a fixed polynomial nonlinearity, which include standing waves of Schrödinger equations. For water with Bond number between 0 and 1/3 it excludes solitary waves near the KdV soliton (in a norm with exponential weights) below some height. No number is given for how small γ or the height must be. The solutions are constructed; these are not stability results and say nothing about all nearby solutions. The scenario was known from formal and numerical work of others, which the paper cites. One lemma uses two inequalities verified by interval arithmetic (`embedded/code/inequalities.py`).

### Paper 13: Borel summation of divergent long-wave series for water waves

[PDF](divergent-series/series.pdf) · [TeX](divergent-series/series.tex)

(A) For solitary gravity waves the square of the Froude number is the Borel sum of its classical series in powers of the height for every height below 0.4 times the depth, and a corresponding formula holds for decay rates 0 < μ < 1 (computer-assisted). The highest and the fastest wave are not covered. The maximum of F over all smooth solitary waves is enclosed in a short interval; its value was found earlier by others, whom the paper cites. (B) Small solitary waves are the Borel sums of their series if no linear wave of nonzero wave number has the speed of infinitely long waves; with exactly one resonant wave number, a localised wave near the KdV wave exists if and only if the two lateral Borel sums are equal. (C) Periodic waves are the Borel sums of their series in an explicit range that is chosen for the computation and does not reach the highest waves. (D) The growth of the coefficients. (E) For all but countably many solitary waves the profile satisfies no algebraic differential equation.

### Paper 14: Primes in the denominators of solitary-wave series

[PDF](primes/primes.pdf) · [TeX](primes/primes.tex) · [programs](primes/code)

For Lagrangian equations with leading wave Γ′² = Γ² − Γ^(q+1), q ≥ 2, whose coefficients have at most the denominators of the Taylor series of sin, tan and similar functions, the paper proves (A) one bound for the power of p in the denominators and a closed system for the leading residues modulo p, and (B) decides for which q and p the curve of the leading wave survives modulo p when the dispersion term of order p − 1 has p in its denominator: for q = 2 for all p ≥ 5, for q = 3, 4, 5 for none, and for q ≥ 6 depending on p modulo q − 1. Primes that divide q − 1 are excluded. This is not a test of integrability. (C) For water waves, expanded in Nekrasov's parameter: the exact power of 2, no factor 3, and Fuss–Catalan numbers as residues. In the classical series in powers of the height the powers of 2 are different and these residues are 0 from the second critical index on. (D) Two sequences of rational numbers for the cubic nonlinearity. A last result, that the height of the wave is not a differentially algebraic function of its speed, is conditional.

## The shorter papers

### 1. Small solitary water waves are the Borel sums of their divergent long-wave series

[PDF](small-waves/small.pdf) · [TeX](small-waves/small.tex) · [programs](small-waves/code)

The classical long-wave series for the solitary wave, F² = 1 + α − α²/20 − 3α³/70 − …, does not converge. The paper proves that for heights 0 < α < 0.03 (in units of the depth) its Borel sum is exactly F² for the solitary wave of the full Euler equations, and determines the growth of the coefficients. The range and the nonvanishing of one constant are proved by computations in ball arithmetic. Papers 3 and 13 extend the range to 0.4. Summability is also shown for internal waves in two layers, in a range for which no number is given.

### 2. Denominators in long-wave series of solitary waves, and Fuss–Catalan congruences for water waves in Nekrasov's parameter

[PDF](denominators/arithmetic.pdf) · [TeX](denominators/arithmetic.tex) · [programs](denominators/code)

Which primes divide the denominators of the rational coefficients in such series, and how often? The paper gives bounds for equations with a KdV leading balance and denominators of factorial type. For the water-wave series F² = 1 + t/2 + 27t²/160 + …, where 1/(1 − t) is Nekrasov's parameter up to a constant factor (by our own derivation, not compared with the original papers), it finds the exact power of 2, shows that 3 never occurs, and shows that leading residues modulo p are given by Fuss–Catalan numbers. The powers of 2 and these residues are different for the series in powers of the wave height. A last section is conditional; its hypotheses are stated there.

### 3. Borel summation of the long-wave series for solitary water waves of height below 0.4 times the depth

[PDF](all-waves/allwaves.pdf) · [TeX](all-waves/allwaves.tex) · [programs](all-waves/code)

Computer-assisted. For every height 0 < α < 0.4 there is exactly one smooth solitary wave, and its F² is the Borel sum of the classical series; a corresponding formula holds for decay rates 0 < μ < 1. The fastest wave (α ≈ 0.796, μ ≈ 1.056) is not covered. The paper explains how the range depends on the variable. It also encloses the maximum of F over all smooth solitary waves (first found by others, whom the paper cites), and shows that for all but countably many waves the profile satisfies no algebraic differential equation.

### 4. Primes in solitary-wave series with a cubic nonlinearity: a Hasse invariant and two sequences of rational numbers

[PDF](cubic/cubic.pdf) · [TeX](cubic/cubic.tex) · [programs](cubic/code)

A sequel to paper 2 for waves with leading term sech, as for the modified KdV equation. The bound for the denominators is the same, but the leading residues modulo p no longer all vanish. They are given by a closed system that contains the Hasse invariant of the phase curve. For k < p they are reductions of one of two sequences of rational numbers that do not depend on p, 1, −1, −5/2, −43/8, … and 1, 1, −1/2, 37/8, …. The example is the β-Fermi–Pasta–Ulam lattice.

### 5. Borel summation of long-wave series for periodic water waves in an explicit range

[PDF](periodic/periodic.pdf) · [TeX](periodic/periodic.tex) · [programs](periodic/code)

Partly computer-assisted. For cnoidal shapes with elliptic nome e^(−T), T ≥ 1, and wave numbers 0 < ε < min(T/4, 1) in units of the conformal depth, periodic gravity waves and their speed parameter are the Borel sums of their long-wave series. The range is chosen for the computation and does not reach the highest waves. The paper also determines the growth of the coefficients for one choice of the quantity that is held fixed; the constant in front depends on this choice.

### 6. A sufficient condition for Borel summability of long-wave series of small solitary waves

[PDF](criterion/criterion.pdf) · [TeX](criterion/criterion.tex) · [programs](criterion/code)

For a class of equations that contains the Euler equations with or without surface tension, Whitham's equation and KdV-type equations of any order, the paper proves, without computer assistance, that small solitary waves near the KdV soliton are the Borel sums of their series if no linear wave of nonzero wave number has the speed of infinitely long waves. The condition is sufficient, not necessary. With exactly one resonant wave number, as for water with Bond number between 0 and 1/3, the two lateral Borel sums exist, and for each small ε a localised solitary wave near the KdV soliton exists if and only if they coincide. No number is given for how small ε must be. Some closely related literature, in particular Lombardi's book of 2000, could not be read in full; the paper says which.

### 7. Sequences of embedded solitons for even dispersion relations with one resonance

[PDF](embedded/embedded.pdf) · [TeX](embedded/embedded.tex) · [programs](embedded/code)

Alfimov, Medvedeva and Pelinovsky conjectured in 2013 that for certain equations localised solitary waves exist, in spite of a resonance, for a sequence of parameter values tending to 0, and Baldomá, Guardia and Pelinovsky proved this in 2024 for one equation. The paper proves it for quadratic–cubic and cubic–quintic nonlinearities and even dispersion relations with one resonance. It also contains first estimates of the loss of mass by radiation. No number is given for how small ε must be. The paper is not about the full water-wave equations. Some related literature could not be read; the paper says which.

### 8. Small solitary waves of KdV type do not exist on water with weak surface tension

[PDF](weak-tension/weak.pdf) · [TeX](weak-tension/weak.tex) · [programs](weak-tension/code)

For every Bond number B between 0 and 1/3 the Euler equations have no solitary wave near the KdV soliton in a norm with exponential weights, if the height is below a bound that depends on B. The proof is without computer assistance, and symmetry of the wave is not assumed. **No number is given for the bound**, and waves with several humps are not covered. The paper also gives the leading term of the exponentially small difference of the two lateral Borel sums. For B close to 1/3 non-existence was proved by S. M. Sun (1999); the text of that paper could not be obtained, and its range is taken from later statements, including one by Sun.

### 9. Radiation damping towards an embedded soliton in finite time in a cubic–quintic Schrödinger equation

[PDF](capture/capture.pdf) · [TeX](capture/capture.tex) · [programs](capture/code)

For the equation of paper 12. On a finite, exponentially long time interval that comes from the proof, the frequency of a radiating pulse follows the law of mass balance and comes close to the frequency of the next lower embedded soliton, if the initial frequency is not close to that of an embedded soliton. The paper also proves the one-sided behaviour in this time: from above the pulse approaches like 1/t, from slightly below it leaves and moves to the next one. The initial data contain a small amount of prepared radiation. Paper 12 replaces the first statement by one for all times. Two inequalities taken from paper 7 were verified by interval arithmetic. No number is given for how small ε must be. The scenario was known from formal and numerical work of others.

### 10. Embedded solitons for polynomial nonlinearities: singularities of the limiting pulse, and the speeds of moving pulses

[PDF](moving/moving.pdf) · [TeX](moving/moving.tex) · [programs](moving/code)

Without computer assistance: (1) for polynomial nonlinearities, if the complex singularities of the limiting pulse nearest to the real axis are four points ±α ± iβ, embedded solitons exist for a sequence of values of the dispersion parameter tending to 0, and if they are the two points ±iβ, there is none near the limiting pulse when the parameter is small; other configurations are not treated; (2) the same holds for dispersion without left–right symmetry; (3) with weak fourth-order dispersion, in the case of four points, moving embedded solitons have speeds close to mπ/(2α), m an integer, in units of the inverse width, and other bounded speeds do not occur in the limit. Stability is not discussed, and no number is given for how small the dispersion must be. That such moving pulses are isolated was known from numerical work of others.

### 11. A radiating solution that converges to an embedded soliton in a cubic–quintic Schrödinger equation

[PDF](eternal/eternal.pdf) · [TeX](eternal/eternal.tex) · [programs](eternal/code)

For each embedded soliton considered in paper 9, and small ε, there is at least one solution that radiates at all times and converges locally to it, with a frequency difference that decreases like 1/t. The solution is constructed backwards from infinite time and is extremely close to the embedded soliton from the beginning. This is not a stability result, and no number is given for how small ε must be. Two inequalities taken from paper 7 were verified by interval arithmetic. The one-sided approach like 1/t was known from formal and numerical work of others. Paper 12 contains this result as Theorem B.

## Versions

- 1.19: two restrictions removed. Paper 14 (Theorems A and B) no longer excludes primes that divide q + 1. In paper 12 the descent (Theorem C) starts from every frequency above ω_*, up to the interval at the upper end; for frequencies very close to ω_* the bound for the initial value is weaker. The other papers are unchanged.
- 1.18: all papers revised after a review of restrictions, variables and names chosen by us; papers 3, 5 and 13 are back with weaker claims (see above). New titles for papers 2 to 7 and 9 to 13. Hypotheses of papers 2, 4 and 14 restated (denominators of factorial type), with short new proofs that they imply the old ones. Paper 12: the descent in a finite time is no longer a main theorem, and the theorem on localised waves is stated separately for equations of KdV type and with a fixed polynomial nonlinearity. The other proofs are unchanged. The entries below use the old titles.
- 1.17: papers 3 (all-waves), 5 (periodic) and 13 (divergent-series) withdrawn while the scope of their claims is reviewed; see above. The files of the other papers are unchanged. The entries below describe the earlier versions as they were.
- 1.16: papers 13 (divergent-series) and 14 (primes) added. Together with paper 12 they unify and replace, as a presentation, papers 1 to 11. Paper 14 contains one new theorem (Theorem B) and a common treatment of all powers q. The files of papers 1 to 12 are unchanged.
- 1.15: paper 12 (leaking-waves) added, which replaces and unifies papers 7 to 11 and part of paper 6 and contains one new theorem (Theorem D). In the descriptions of papers 9 and 11 above, the words "without computer assistance" are corrected: both use a lemma of paper 7 that rests on two inequalities verified by interval arithmetic. The files of papers 1 to 11 are unchanged.
- 1.14: paper 9 (capture) replaced by version 3. The proofs of its Theorems 1 and 4 in version 2 had a gap (a term in the estimate of the emitted wave had been omitted), which is closed by a changed construction. The statements are unchanged. The other papers are unchanged; paper 11 uses only parts of paper 9 that are not affected.
- 1.13: paper 11 added. Also small-waves, criterion (paper 6) and capture (paper 9): remarks on earlier work corrected or added, and the notes on how far the cited papers were read updated. No theorem or proof has changed. The other papers are unchanged.
- 1.12: paper 10 added. Papers 1 to 9 are unchanged.
- 1.11: paper 9 replaced by version 2, with two new theorems (behaviour above and below a wave without radiation; uniqueness of these waves). The theorem and corollary of version 1 are unchanged. Papers 1 to 8 are unchanged.
- 1.10: paper 9 added. Papers 1 to 8 are unchanged; paper 9 takes up the question of the slow decay left open in paper 7.
- 1.9: paper 8 added. Papers 1 to 7 are unchanged; the last sentences of paper 6 on water with weak surface tension are superseded by paper 8.
- 1.8: paper 7 added. Papers 1 to 6 are unchanged.
- 1.7: paper 6 added. Papers 1 to 5 are unchanged.
- 1.6: paper 5 added. Papers 1, 2, 3 and 4 are unchanged.
- 1.5: statements with "small", "near" and similar words now have explicit numbers where we have them. Paper 1: Theorem 1 holds for μ < 0.3 and α < 0.03 (new Section 6, computer-assisted). Paper 2: the range of the Borel sum is stated. Paper 3: new Theorem 13, μ < 1 and α < 0.4 (computer-assisted), and Theorem 11(a) is restated. Paper 4: |τ| ≤ 1/20 in Theorems 3 and 4. There is still no number for the two-layer theorem in paper 1 and for the index from which the signs of the coefficients alternate; the paper says so.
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
    python smallfinal.py              # part of the proof (explicit ranges); see README_ranges.md for the runs before it
    python signs.py 80                # signs of the coefficients up to n = 80
    python two_layer_check.py 1 17    # numerical table; cases 2 18 and 3 17 likewise
    python two_layer_orders.py 1 22   # error against the order; cases 1, 2, 3

Paper 2, in `denominators/code` (checks only; the proofs do not depend on them, apart from the first coefficients named in the text):

    sh run_all.sh 60                  # short version, under a minute
    sh run_all.sh                     # up to n = 229 as in the paper; about 10 to 15 minutes

`denominators.py` also prints lines on the coefficients of powers of S. The paper makes no claim about these, and the bounds do fail there.

Paper 3, in `all-waves/code` (part of the proof; needs Python 3.13, about 2.5 hours on four cores; see the README there):

    ./all.sh
    ./gap.sh

For Theorem 1(b) (Theorem 14 of version 3) see `all-waves/code/README_mualpha.md` (about 20 minutes more; the last step alone takes about a minute).

Paper 4, in `cubic/code` (checks only; the proofs do not depend on them):

    sh run_all.sh                     # about a minute

Paper 5, in `periodic/code` (part of the proof; about 12 minutes on four cores; see the README there):

    python lemma.py
    python summary_iv.py              # checks the records; see the README for the runs that produce them

Paper 6, in `criterion/code` (checks only; the proofs do not depend on them; a few minutes):

    sh run_all.sh

Paper 7, in `embedded/code` (about a minute and a half; only the two inequalities in `inequalities.py` are part of a proof):

    sh run_all.sh

Paper 8, in `weak-tension/code` (checks only; the proofs do not depend on them; a few minutes):

    sh run_all.sh

Paper 9, in `capture/code` (an illustration; the proof does not depend on it; about four minutes):

    sh run_all.sh

Paper 10, in `moving/code` (an illustration; the proofs do not depend on it; under a minute):

    sh run_all.sh

Paper 11, in `eternal/code` (checks of formulas and an illustration; the proof does not depend on them; under a minute):

    sh run_all.sh

Paper 14, in `primes/code` (a check for general q; the proofs do not depend on it; a few seconds). The checks for q = 2 and q = 3 are those of papers 2 and 4:

    python general_power.py

## Licenses

Papers: CC BY 4.0. Programs: MIT. See [LICENSE.md](LICENSE.md).
