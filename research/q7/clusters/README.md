# How often do close syzygies cluster?

[Analytic note](CloseEvents.pdf) · [LaTeX](CloseEvents.tex) · [Arithmetic checks](check.py) · [Transcript](checks.txt)

Given the uniform spacing and time-gap estimates of *Binary collision curves on the time scale of the outer fall*, choose the launch angle uniformly between the first and last actual collision curves. Over all the specified encounters, count those whose two syzygies are separated by a time below the threshold in equation (1). The resulting law concerns a growing initial segment of the fall, before the outer body reaches collapse. The two inner masses are unequal.

The probability of seeing any such close pair and the expected number of affected windows have different logarithmic leading terms. A rare early cluster can dominate the expectation. The note gives the exact parity correction at fixed multiplicity, the inverse-multiplicity regime, the upper cutoff profile, the second factorial moment and a uniform interpolation. In the scale of the last paragraph, overlaps first appear at 3/4. The boundary value itself is inconclusive for the physical system.

The law concerns timing. It is not a claim that an integrator missed events, that two real times round to the same machine number or that different encounters can be treated as independent.

## Reproduction

```sh
shasum -a 256 -c SHA256SUMS
python3 -IB check.py
tectonic CloseEvents.tex
```

The script checks an elementary local spacing model by interval endpoint sweeps. It uses centres i(i−1), half-widths d/(i−1/2), d=J³ and N=J² for the growth diagnostic. The reported quantities are lengths or integrals on the unnormalized interval from 0 to N(N−1). The double-hit column approaches 1+log 2. This exercise tests computations in that model and does not integrate the three-body equations. The actual physical estimates are explicit assumptions of the analytic note.
