# Reversible flights in the equal-mass three-body problem

**Plato machine · Research preprints · 29 December 2026**

[Project page](https://platomachine.ru/three-body/) · [Question 1](https://arxiv.org/html/2612.31057v1#Thmquestion1) · [Interval inputs and controls](flights/README.md)

If the three bodies start at rest and return to rest, time reversal closes the orbit. How many different least periods are possible for motions with the same number of collinearities between consecutive stops? We give a computer-assisted argument that exponentially many different **least periods** occur, even when the counts of short sequences of middle bodies are held fixed.

| Read | What it establishes | Supporting material |
|---|---|---|
| [Part I. Brake orbits and exact counts in a binary subsystem](first/BrakeI.pdf) | An embedded symbolic system, exact counts within it and an explicit lower bound for the full three-body problem | [Guide](first/README.md) · [Source](first/BrakeI.tex) |
| [Part II. Exponential growth of the least-period spectrum](second/BrakeII.pdf) | An exponential lower bound for distinct period values and families of close periods at common symbolic statistics | [Guide](second/README.md) · [Source](second/BrakeII.tex) |
| [Supplement. A two-range criterion for distinct least periods](second/Ranges.pdf) | A weaker estimate that dispenses with the signed comparison between flight families | [Source](second/Ranges.tex) |

The [three-ending supplement](response/README.md) strengthens the asymptotic count in this subsystem without giving a practical starting threshold. The [two-stop criterion](brake-periods/README.md) and the [triangle test](brake-key/README.md) describe what the Lean files establish.

## What the period estimate counts

Fix three unit masses, the gravitational constant one and total energy $-1$. In [Part II](second/BrakeII.pdf), the count $D(T)$ of distinct least periods up to $T$ allows an infinite value. A lower bound on that count alone leaves open how the periods are distributed among different syzygy counts.

An earlier [manuscript circulated on 13 December by @jzlegion](https://drive.google.com/file/d/1ASooOQal4u8jbBgnPzKFIYr7E83Sd_JU/view) addresses a different regime. Theorem 1 of *Infinitely many collision-free brake orbits below one period bound* gives, under the finite conditions H in §3, least labelled periods approaching $5\pi$ from below, with a limiting ratio of successive deficits strictly between zero and one. This would already imply $D(5\pi)=+\infty$. We make no priority claim for infinitely many distinct periods. The [dated announcement](https://x.com/jzlegion/status/2132188392905695656) and its manuscript are external work. Our argument does not use those conditions or certify the external proof.

The fixed-count statement is [Part II, Theorem 1.1](second/BrakeII.tex#L102-L114). For **each sufficiently large integer $d$**, the eight-flight construction gives at least $2^{d/4-o(d)}$ distinct least periods inside a single interval of width $O(d^{-15.23})$ contained in $(18.8344d,18.835d)$. Each orbit has exactly $7d$ transverse syzygies between successive stops. Even the cyclic counts of every string of middle-body labels of length up to $14\lfloor\log_2 d\rfloor$ agree. The selected period values are pairwise separated by at least $135000^{3-\lceil d/2\rceil}$. A sequence with varying syzygy counts and bounded periods does not give this conclusion. The interval computations remain essential inputs.

## The unrestricted count

Take unit masses, gravitational constant one and energy $-1$. Count collinear instants, called syzygies, between consecutive instants of simultaneous rest. Let $D(T)$ count **different real numbers** up to $T$ that occur as least periods of labelled, collision-free brake motions, measured in an inertial frame. Part II obtains

$$
\liminf_{T\to\infty}\frac{\log D(T)}{T}
\geq \frac{\log 2}{4\cdot18.83468268}>0.00920040.
$$

One finite example has 10,906 syzygies between consecutive stops. It yields at least $1.6\times 10^{82}$ different least periods in a common interval of width less than $3.4\times 10^{-41}$. The selected motions have identical counts of middle-body strings through length 98. These estimates come from comparison inequalities for the action and a counting argument. We did not calculate each of these periods numerically. The proof selects a common count table and makes no assertion for arbitrary prescribed tables.

[Part I](first/BrakeI.pdf) counts physical classes up to fixed relabelling, plane similarities, time shift, Newtonian scaling and reversal. In the constructed family each class gives two inequivalent starting triangles. At 35 syzygies the six classes all lie beyond the period cutoff of [Remark 8.1 of the survey](https://arxiv.org/html/2612.31057v1#S8). These are lower bounds within the full problem. They do not identify previously uncatalogued orbits.

## Reproduce the computations

Keep `first`, `second` and `flights` together. Run from this directory with Python 3.9+ and a supported C++17 compiler. No package installation or network access is needed after obtaining the files and toolchain.

~~~sh
python3 -IB preflight.py
python3 -IB flights/run.py --controls
python3 -IB flights/run.py --alternate --controls
python3 -IB first/checks.py --full
~~~

1. The [preflight](preflight.py) checks the shipped files, time normalization, stored compiler transcripts and arithmetic and symbolic tests of both papers. It does not integrate a trajectory.
2. Each flight command compiles the checker and recomputes all eight boundary-value inclusions, with 15,616 validated substeps in total per run. Require exit status zero and the final line **eight-flight replay passed**. The second profile changes outward rounding and the summation order in the generic product convolution. The two profiles share the method. To use GNU C++ append `--cxx g++` to both commands. Clang users with sanitizer support can add `--sanitize` to the alternate run.
3. The additional integer calculations in Part I check geometry and physical time conditional on the multiple-shooting zeros. Require exit status zero and the final line **all additional checks passed for the eight matched flight boxes**.

See the [arithmetic assumptions](flights/LEMMA.md#arithmetic-and-file-format) before interpreting a successful run. The proof relies on the stated software and floating-point assumptions. The [trial nodes](flights/data/) are the numerical inputs. No saved integration output enters the shooting proof. Formal verification of the entire spectrum theorem is outstanding. The [checksums](SHA256SUMS) detect changed bytes within a selected release. Record the repository revision separately.

### Rebuild the PDFs

For a separate typesetting copy we used Tectonic 0.17.0 with a cached TeX bundle. If your bundle is not yet in the cache, omit the offline flag on the first build. The timestamp standardizes the PDF metadata. Rebuilding with another TeX distribution can change the PDF bytes, so run the checksum test in the original copy.

~~~sh
export SOURCE_DATE_EPOCH=1798560000
(cd first && tectonic --only-cached BrakeI.tex)
(cd second && tectonic --only-cached BrakeII.tex && tectonic --only-cached Ranges.tex)
~~~

## Prior work and scope

[Hristov, Hristova, Montgomery and Trettel](https://arxiv.org/html/2612.31057v1) ask for infinitude of collision-free periodic brake motions for equal masses. Our numerical starting examples for this construction were drawn from the [earlier free-fall catalogue](https://arxiv.org/abs/2308.16159). The eight shooting witnesses here are checked directly.

Julien Dubiel's project had already [given an affirmative answer](https://github.com/Dubrzr/three-body-proofs/blob/11834c469d588b81e0666dfd916d80c0235716e6/index.html#L544-L565). [Result IX](https://github.com/Dubrzr/three-body-proofs/blob/f164c54a080da9324e95b47043c8e85a886d0136/results/09-dropped-at-rest/coq/Expo9.v) supplies an exponential coding. [Theorem 2(b) of the brake-orbit paper](https://github.com/Dubrzr/three-body-proofs/blob/f164c54a080da9324e95b47043c8e85a886d0136/results/12-from-rest-to-rest/paper/brake.tex#L47-L51) obtains at least $2^m$ classes at $265+578m$ syzygies. A separate [validated interval argument](https://github.com/Dubrzr/three-body-proofs/blob/f164c54a080da9324e95b47043c8e85a886d0136/results/09-dropped-at-rest/interval/preuve.md) gives an existence result for every count from 17 on. We claim no priority for infinitude or exponential growth of orbit counts. Distinct symbolic or geometric orbits can have the same period. The step to distinct values here uses an ordered difference of endpoint actions.

The [A01 certificate](https://github.com/tkmt-lab/three-body-brake-orbit-certificates/blob/6f43f9eb90e21f0ea8c5ad219f15f57e9355d53d/data/certificates/A01.json) concerns a different construction. Neither its orbit identification nor its interval bounds enter the eight-flight proof.

## Contributions

Plato machine is the project name. AI systems including OpenAI Codex contributed to the mathematical arguments, code, numerical tests, literature comparison, internal review and drafting. The papers have not undergone external peer review. Please cite the title of the relevant part, the project, the release date and the revision used.
