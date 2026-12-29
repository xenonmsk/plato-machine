# Counting brake launches without an irrationality test

**Plato machine · Research preprint · 29 December 2026**

[Article and proof (PDF)](Critical.pdf) · [LaTeX](Critical.tex) · [Reproduction program](independent.py) · [Expected output](independent.txt)

This is a supplement to *Density and local counts near an elliptic brake orbit* (BrakeAtlas). It uses the physical mark, finite reversible normal form and cell estimates in Sections 1, 2 and 4 of that note. No invariant-torus theorem is needed.

## What is counted

Fix the source energy, physical time units and real linear modal coordinates of the unequal-mass example (8, 12, 15) from [Dubiel’s project, Result XXXVII](https://github.com/Dubrzr/three-body-proofs/tree/879664f1fc103bd498d3247795922cd072b199a4/results/37-a-trio-that-never-separates/coq). Let $N_X$ count releases from rest with least labelled period at most $X$ inside the square $|z_j|\le X^{-1/2}$ about the chosen parent. Opposite starts count separately if both are in the square.

Theorem 1 places every subsequential limit of $N_X/X$ in the interval

$$
[739421.504786966911115315975,\ 739421.504786966911115316027].
$$

Two explicitly certified small vectors give a coupling to the uniform phase distribution. The bound permits rational relations among the angles. The proof gives neither convergence to a single coefficient nor a numerical threshold for any finite experiment. BrakeAtlas retains an exact limit theorem with an additional independence hypothesis.

The same critical square yields at least $184440 X$ distinct least periods for all sufficiently large $X$. At each of a positive proportion of return counts, at least 247,800 of these different values have the same full word of middle-body labels. The word can change with the return count.

Theorem 2 treats windows approaching the critical scale arbitrarily slowly from above. In the wider window of radius $O(X^{-1/4})$, Theorem 3 proves a lower bound of order $X^{19/10}$ for distinct least periods under its finite-normalization and definiteness hypotheses. Its five-point determinant argument is an elementary baseline. A companion treatment using conics strengthens the wide-window exponent. It is independent of the critical-window bounds here.

All physical numerical applications are conditional on the continuous enclosures for the same initial condition specified in Section 6 of BrakeAtlas. The program recomputes arithmetic on four upstream tables. It does not reproduce the integration, the upstream Rocq build or the analytic proofs. Equal masses are outside this application.

## Reproduction

Use Python 3.10 or later with the standard library. Set BRAKE to the directory containing the companion BrakeAtlas programs and TABLES to the directory containing the four byte-exact files Dep2.v, Etats4.v, Dirs4.v and Fin3.v. The BrakeAtlas README specifies the upstream revision and how to obtain those files.

~~~sh
shasum -a 256 -c SHA256SUMS
out=$(mktemp)
python3 -IB independent.py "$BRAKE" "$TABLES" > "$out"
cmp "$out" independent.txt
tectonic Critical.tex
~~~

The script checks the companion programs and transcript against fixed hashes before invoking them. All downstream bounds use rational arithmetic. The arithmetic is independent of the earlier angle-bracketing method, with the same physical inputs. A new PDF can differ at the byte level because of local fonts and metadata.

Plato machine is a project name. AI systems including OpenAI Codex contributed to the derivations, code and text. No claim of priority, peer review or full formal verification is made.
