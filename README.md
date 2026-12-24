# Long-wave series of solitary water waves

Fourteen preprints by KAWABE Reona (independent researcher), December 23 and 24, 2026, with the programs that belong to them.

**Status: not peer reviewed, and not yet checked by a human expert.** The work was carried out with Claude (Anthropic), a large language model, which did most of the technical work, including finding the statements and proofs, writing the programs and drafting the text. The author chose the problems and goals and has not checked every step of the proofs. Each paper has a section on this. Reports of errors are very welcome (please open an issue).

**Where to start.** Papers 12, 13 and 14 are the three main papers. They unify and replace, as a presentation, the shorter papers 1 to 11, which remain here as a record, for the programs and for some details.

| Main paper | Subject | Replaces |
|---|---|---|
| [13](divergent-series/series.pdf) | the divergent series determines the wave | 1, 3, 5, first part of 6, the part of 8 on series |
| [12](leaking-waves/leaking.pdf) | what becomes of a wave that leaks ripples | 7 to 11, the part of 6 on ripples |
| [14](primes/primes.pdf) | primes in the denominators of the series | 2, 4 |

## Main paper on leaking waves (paper 12): What becomes of a solitary wave that leaks ripples

[PDF](leaking-waves/leaking.pdf) · [TeX](leaking-waves/leaking.tex)

**Read this one instead of papers 7 to 11.** It replaces and unifies them, together with the part of paper 6 on ripples, for wider ranges and with one new theorem. For a light-pulse model with weak fourth-order dispersion it proves: (A) the frequencies without radiation form a sequence with gaps of order ε; (B) a radiating pulse descends to the next lower such frequency and slows down there; (C) near each such frequency there is a pulse that radiates at all times and stays for ever; (D, new) from every frequency in a gap, not too close to its ends, starts at least one pulse that descends through the gap and then stays for ever. A static part (E) treats a general class of equations, including water waves with weak surface tension: for each Bond number between 0 and 1/3 there is no solitary wave without ripples near the KdV wave below some height, for which no number is given. The paper does not prove stability, does not say that all pulses stay, and gives no number for how small ε must be. One lemma uses two inequalities in one variable that were verified by interval arithmetic (`embedded/code/inequalities.py`); the rest is on paper. The scenario was known from formal and numerical work of others, which the paper cites. Papers 7 to 11 remain here as a record and for some details, such as dispersion without left–right symmetry (paper 10).

## Main paper on the divergent series (paper 13): Divergent long-wave series that determine water waves exactly

[PDF](divergent-series/series.pdf) · [TeX](divergent-series/series.tex)

**Read this one instead of papers 1, 3 and 5, the first part of paper 6 and the part of paper 8 on series.** It proves: (A, partly computer-assisted) one Borel integral with rational coefficients gives the squared Froude number of solitary gravity waves for all 0 < z < 0.995, a range that contains the fastest wave; (B) for a general class of equations, small solitary waves are the Borel sums of their series if no short wave travels at the speed of infinitely long waves, and if exactly one does, a wave without ripples exists if and only if two lateral sums agree, which for water with Bond number between 0 and 1/3 they do not; (C, computer-assisted) the same as (A) for periodic waves in an explicit range; (D) the growth of the coefficients, with a constant that is the same for the solitary wave and all periodic waves (that it is not zero is computer-assisted); (E) for all but countably many solitary waves the profile satisfies no algebraic differential equation. New compared with the earlier papers is mainly one common proof of summability in place of three. No number is given in (B) for how small the waves must be. That there is one wave for each value of z, and the location of the maximal Froude number, were shown earlier by others; the paper says so. The programs are those of papers 1, 3, 5, 6 and 8.

## Main paper on the primes (paper 14): Primes in the denominators of solitary-wave series

[PDF](primes/primes.pdf) · [TeX](primes/primes.tex) · [program](primes/code)

**Read this one instead of papers 2 and 4.** It treats equations with leading wave Γ′² = Γ² − Γ^(q+1) for all integers q ≥ 2 in one frame (q = 2 is the KdV case, q = 3 the modified KdV case). It proves (A) one bound for the power of p in the denominators and a closed system for the leading residues modulo p, and (B, new) decides for which q and p the curve of the leading wave survives unchanged modulo p when the dispersion term of order p − 1 is the only critical one: for q = 2 for all primes p ≥ 5, for q = 3, 4, 5 for none, and for q ≥ 6 depending on p modulo q − 1; primes that divide q² − 1 are excluded. This is not a test of integrability. (C) and (D) are the results of papers 2 and 4 on water waves and on two sequences of rational numbers. A last result, on algebraic differential equations, is conditional. We found no earlier version of (B), but the search was limited; the paper says what was searched.

## 1. Small solitary water waves are the Borel sums of their divergent long-wave series

[PDF](small-waves/small.pdf) · [TeX](small-waves/small.tex) · [programs](small-waves/code)

The classical long-wave series for the solitary wave, F² = 1 + α − α²/20 − 3α³/70 − …, does not converge. The paper gives a proof that for heights 0 < α < 0.03 (in units of the depth) its Borel sum is exactly F² for the solitary wave of the full Euler equations, and determines the growth of the coefficients. The range and the nonvanishing of one constant are proved by computations in ball arithmetic. Summability is also shown for internal waves in two layers, in a range for which no number is given.

## 2. Denominators in long-wave series of solitary waves, and Fuss–Catalan congruences for water waves

[PDF](denominators/arithmetic.pdf) · [TeX](denominators/arithmetic.tex) · [programs](denominators/code)

Which primes divide the denominators of the rational coefficients in such series, and how often? The paper gives bounds for a general class of equations with a KdV leading balance. For the water-wave series F² = 1 + t/2 + 27t²/160 + … it finds the exact power of 2, shows that 3 never occurs, and shows that leading residues modulo p are given by Fuss–Catalan numbers. A last section, on algebraic differential equations, is conditional; its hypotheses are stated there.

## 3. One Borel integral for all solitary water waves up to and beyond the fastest one

[PDF](all-waves/allwaves.pdf) · [TeX](all-waves/allwaves.tex) · [programs and records](all-waves/code)

Let F be the Froude number, q the speed at the crest divided by the speed at infinity, and z² = 1 − F²q³. The paper gives a computer-assisted proof that the Borel integral of the divergent series F² = 1 + z²/2 + 27z⁴/160 + … equals F² for every wave with 0 < z < 0.995, a range that contains the fastest wave. The same is proved with the height α as the variable for 0 < α < 0.4, and with the decay rate μ (F² = tan μ/μ) as the variable for 0 < μ < 1. The same methods give 1.294210977800974787 < F_max < 1.294210977800974811. The proof uses the results of paper 1. Earlier work by others on the maximal Froude number and on uniqueness is cited in the paper.

## 4. Primes in solitary-wave series with a cubic nonlinearity: a Hasse invariant and an oscillator pulled to its mean

[PDF](cubic/cubic.pdf) · [TeX](cubic/cubic.tex) · [programs](cubic/code)

A sequel to paper 2 for waves with leading term sech, as for the modified KdV equation. The bound for the denominators is the same, but the leading residues modulo p no longer all vanish. They are given by a closed system that contains the Hasse invariant of the phase curve. The first p of them are reductions of one of two sequences of rational numbers that do not depend on p, 1, −1, −5/2, −43/8, … and 1, 1, −1/2, 37/8, …, and these belong to an oscillator equation without primes. The example is the β-Fermi–Pasta–Ulam lattice.

## 5. Periodic water waves are the Borel sums of their divergent long-wave series

[PDF](periodic/periodic.pdf) · [TeX](periodic/periodic.tex) · [programs and records](periodic/code)

Paper 1 for periodic waves. The long-wave expansion starts with the cnoidal wave, and its shape is labelled by T > 0 (e^(−T) is the elliptic nome; T → 0 is the solitary wave). With ε = 2π × (conformal depth)/(wavelength), the paper gives a computer-assisted proof that for all T ≥ 1 and 0 < ε < min(T/4, 1) the wave exists and its speed parameter, Fourier coefficients and crest height are exactly the Borel sums of their series. At the ends of the range the wave height is up to 0.24 of the depth. It also shows that, for every T > 0 and with a slightly different labelling, the series of the crest height diverges, with a growth constant that is the same as for the solitary wave. Waves with T < 1 and the highest waves are not covered by the first result. Some of the older literature on the existence of such waves could not be consulted; the paper says which.

## 6. When is a small solitary wave the Borel sum of its divergent long-wave series?

[PDF](criterion/criterion.pdf) · [TeX](criterion/criterion.tex) · [programs](criterion/code)

A common frame for the results on solitary waves above. For a class of equations that contains the Euler equations with or without surface tension, Whitham's equation and KdV-type equations of any order, the paper proves on paper, without computer assistance, that small solitary waves are the Borel sums of their series if no short wave travels at the speed of infinitely long waves. If exactly one short wave does, as for water with Bond number between 0 and 1/3, the two lateral Borel sums exist, and for each small ε a true solitary wave without ripples (near the KdV wave) exists if and only if they coincide. Whether this happens for water is not decided. No number is given for how small ε must be. Some closely related literature, in particular Lombardi's book of 2000, could not be read in full; the paper says which.

## 7. Infinitely many solitary waves without ripples for general dispersion relations

[PDF](embedded/embedded.pdf) · [TeX](embedded/embedded.tex) · [programs](embedded/code)

When a short wave travels with a solitary wave, the solitary wave usually carries exponentially small ripples. Alfimov, Medvedeva and Pelinovsky conjectured in 2013 that for certain equations the ripples vanish at infinitely many parameter values, and Baldomá, Guardia and Pelinovsky proved this in 2024 for one equation. The paper proves it for quadratic–cubic and cubic–quintic nonlinearities and general even dispersion relations with one resonance; an example is a model for light pulses with fourth-order dispersion. For that model it also shows that the other waves lose mass at a rate given by the square of the ripple amplitude, for times up to e^(c/ε), c < π/8, if the quintic coefficient is at most 1/10. The lifetime of these waves is not determined, and no number is given for how small ε must be. The paper is not about the full water-wave equations. Some related literature could not be read; the paper says which.

## 8. Small solitary waves of KdV type do not exist on water with weak surface tension

[PDF](weak-tension/weak.pdf) · [TeX](weak-tension/weak.tex) · [programs](weak-tension/code)

Answers, for the Euler equations, the question left open in paper 6. For every Bond number B between 0 and 1/3 there is no solitary wave without ripples near the KdV wave, if the height is below a bound that depends on B. The proof is on paper, without computer assistance, and symmetry of the wave is not assumed. **No number is given for the bound**, and waves with several humps are not covered. The paper also gives the leading term of the exponentially small difference of the two lateral Borel sums. For B close to 1/3 non-existence was proved by S. M. Sun (1999); the text of that paper could not be obtained, and its range is taken from later statements, including one by Sun.

## 9. A leaking solitary wave is slowed down by the next wave without ripples

[PDF](capture/capture.pdf) · [TeX](capture/capture.tex) · [programs](capture/code)

A sequel to paper 7 for the light-pulse model with fourth-order dispersion. A pulse that is in resonance with a short wave loses mass by exponentially weak radiation. The paper proves, on paper apart from two inequalities in one variable that are taken from paper 7 and were verified by interval arithmetic, that its frequency follows the expected law of mass balance long enough to come close to the next lower frequency without radiation, where it becomes slow, instead of fading away in this time. The initial pulse is prepared: it contains the radiation emitted shortly before, and it must not itself be almost radiationless. The paper also shows (since version 2) that near such a frequency the pulse behaves differently on the two sides: from above it approaches like 1/t without passing, from slightly below it leaves and moves to the next one (each for a long but finite time), and that the values ε_n of paper 7 are, for this model, unique for each large n. Nothing is proved for all times, and no number is given for how small ε must be. The scenario was known from formal and numerical work of others on related equations; the paper cites it, and says which literature was read only in part. Version 3 closes a gap in the proofs of version 2; the statements are unchanged.

## 10. Speeds at which a light pulse moves without ripples, and how singularities decide whether such pulses exist

[PDF](moving/moving.pdf) · [TeX](moving/moving.tex) · [programs](moving/code)

A sequel to paper 7 for general light-pulse equations. The paper proves on paper, without computer assistance: (1) for every polynomial nonlinearity, if the complex singularities of the limiting pulse nearest to the real axis are four points ±α ± iβ, waves without ripples exist for infinitely many values of the dispersion parameter, and if they are two points on the imaginary axis, there is none near the limiting pulse when the parameter is small; (2) the same holds for dispersion without left–right symmetry; (3) with weak fourth-order dispersion, pulses that move without ripples have speeds close to mπ/(2α), m an integer, in units of the inverse width, and other bounded speeds do not occur in the limit. The infinite number refers to the limit of weak dispersion, not to one given material. Stability is not discussed, and no number is given for how small the dispersion must be. That such moving pulses are isolated was known from numerical work of others; some related literature was read only in part or not at all, and the paper says which.

## 11. A leaking solitary wave that stays for ever near a wave without ripples

[PDF](eternal/eternal.pdf) · [TeX](eternal/eternal.tex) · [programs](eternal/code)

A sequel to paper 9 for the same light-pulse model. For each frequency without radiation considered there, and small ε, the paper proves, on paper apart from two inequalities in one variable that are taken from paper 7 and were verified by interval arithmetic, that there is at least one pulse that radiates at all times and nevertheless approaches the pulse without radiation for ever, with a frequency difference that decreases like 1/t. The solution is constructed backwards from infinite time. It is extremely close to the pulse without radiation from the beginning; the paper does not say that pulses starting further away behave in this way for ever, does not prove stability, and gives no number for how small ε must be. That such pulses approach from one side like 1/t was known from formal and numerical work of others; the paper cites it, and says what was read only in part. An earlier version of the proof contained a gap that repeated checks by the AI had missed; see the section on AI tools.

## Versions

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

Paper 4, in `cubic/code` (checks only; the proofs do not depend on them):

    sh run_all.sh                     # about a minute

Paper 3, in `all-waves/code` (part of the proof; needs Python 3.13, about 2.5 hours on four cores; see the README there):

    ./all.sh
    ./gap.sh

For Theorem 13 see `all-waves/code/README_mualpha.md` (about 20 minutes more; the last step alone takes about a minute).

Paper 5, in `periodic/code` (part of the proof; about 12 minutes on four cores; see the README there):

    python lemma.py
    python summary_iv.py              # checks the records; see the README for the runs that produce them

Paper 6, in `criterion/code` (checks only; the proofs do not depend on them; a few minutes):

    sh run_all.sh

Paper 7, in `embedded/code` (about a minute and a half; only the two inequalities in `inequalities.py` are part of a proof):

    sh run_all.sh

The `.pkl` files in `all-waves/code/fine` and `all-waves/code/F2` are Python pickles. Load pickles only from sources you trust.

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
