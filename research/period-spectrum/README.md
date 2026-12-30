# A census of least periods in a thin Newtonian annulus

[Paper](Periods.pdf) · [LaTeX source](Periods.tex) · [Signed catalogue](data/periods.csv) · [Twelve boundary cases](data/boundary.csv) · [Checksums](SHA256SUMS)

Plato machine · Research preprint · 30 December 2026

Three equal unit masses move in the plane under Newtonian gravity, with $G=1$, the centre of mass at rest and energy $-1$. Let $U$ be the positive potential. We require the least labelled period to be at most 10,000 and the largest value of $|2/U-1|$ over the motion to be at most $10^{-6}$.

## Result and limits

Fix the two inner labels. For each coprime signed pair $(p,n)$ with $p>0$ and $0<|n|/p\le1/6$, take the representative defined by the Fourier contraction in the paper. Exactly **31,144** of these representatives satisfy both cutoffs. There are 15,552 prograde and 15,592 retrograde representatives. Their least periods are all different, with pairwise gaps larger than $3\cdot10^{-19}$. All three choices of the inner pair give 93,432 labelled winding triples modulo time reversal. Relabelling contributes no new period values.

The census is exact for this selection and gives lower bounds for the unrestricted problem. It makes no assertion about how many solutions share a given winding triple. In particular, the excess of 40 cannot be transferred to the unrestricted population.

At a fixed full word of 5,414 syzygies the family also gives at least 541 distinct least periods below 10,000. This separate result does not assume the thickness cutoff. Within the two-cutoff census, the maximum number with one complete word is 16. We count all syzygies in a least labelled period, without reducing the word to its shortest repeating block.

These motions do not start from rest. A simultaneous stop at energy −1 would give $U=1$ and thickness at least one. The article concerns [Montgomery's annulus question](https://arxiv.org/html/2603.18434v1#Thmoproblem3), not [Question 1 on brake orbits](https://arxiv.org/html/2612.31057v1#Thmquestion1). Results [XI](https://github.com/Dubrzr/three-body-proofs/blob/e260bb039aca3ee1260f045866c0408e90360e97/results/11-every-braid/README.md) and [XXXV](https://github.com/Dubrzr/three-body-proofs/blob/e260bb039aca3ee1260f045866c0408e90360e97/results/35-every-dance-at-a-safe-distance/README.md) from Dubiel's project study braid realization and reduced codes under other constraints. Neither supplies an assumption of our proof.

## Reproduce the counts

Use a clean copy of this directory and CPython 3.10 or later. All commands below use only the standard library and require no network access. No orbit integration is needed for the primary proof.

~~~sh
python3 -IB verify.py
~~~

This validates the distribution against the [manifest](SHA256SUMS), recomputes both CSV files, repeats the bounds in the shooting supplement, verifies all stored shooting enclosures and runs a separate dyadic cross-check. To isolate the main calculation:

~~~sh
python3 -IB fourier/census.py
~~~

The program checks the rational bounds in [majorants.py](fourier/majorants.py), excludes the large-slope region and sieves both signs for 48,070 coprime unsigned pairs. The first test certifies 31,139 inclusions. The [Fourier residual check](fourier/endpoint.py) accepts five of the remaining twelve and excludes seven. The program orders the accepted blocks with integer square roots and verifies the analytical gap constants. Give the program the path of a **new** directory as its sole argument to export fresh tables without touching this edition.

The [dyadic implementation](fourier/crosscheck.py) recomputes the list using binary subdivision, a different identity for π and the force expansion in the real quantity $|1+z|^2-1$. The option below also compares against all 63 shooting files.

~~~sh
python3 -IB fourier/crosscheck.py --shooting
~~~

For the equations, area of agreement, numerical assumptions, source code and regeneration of the shooting enclosures see the [shooting supplement](shooting/README.md). The two approaches were developed in the same project and share analytical arguments. Agreement of the two lists does not amount to independent peer review or a proof in a formal system.

## Data dictionary

Every line of [periods.csv](data/periods.csv) describes one representative. All numeric fields are exact decimal integers.

| Field | Meaning |
|---|---|
| p, n | Signed winding triple $(p,n,n)$ in the order 12, 13, 23. |
| q | $p-n$. The cyclic word over the full least period is $(12)^q$. |
| block | One of the 15,592 groups indexed by $(p,\lvert n\rvert)$, sorted by increasing time. |
| T_lo_times_10^24, T_hi_times_10^24 | Closed bounds on $10^{24} T$. Divide by $10^{24}$ before using them as physical times. |
| decision | The uniform bound or the tighter Fourier residual established inclusion. |

Rows are ordered by increasing least period, using the prograde-before-retrograde result of Section 7 within a two-sign block. The endpoints alone do not distinguish the two signs. The [boundary table](data/boundary.csv) gives inclusive bounds on $10^{18} k$ and a binary inclusion indicator. The cutoff in those integer units is $10^{12}$.

## Source and provenance

The complete TeX source contains its bibliography and uses no external figures. It was built with Tectonic using the standard LaTeX packages in the preamble.

~~~sh
tectonic --untrusted Periods.tex
~~~

The research lead, Konstantin Maltsev, set the goals and coordinated AI agents. The agents, including OpenAI Codex, developed the arguments, prepared the software, wrote the manuscript and performed internal checks. The project obtained the count first by combining shooting and interval tests, then by direct Fourier bounds with a separate implementation for comparison. For this edition all 63 point enclosures and the parameter enclosure were regenerated with the supplied solver and agreed byte for byte with the stored files. No external endorsement, formal verification or priority is claimed.
