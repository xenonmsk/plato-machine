# Three endings and the scale of the least-period spectrum

[Supplementary manuscript](Response.pdf) · [TeX entry point](Response.tex) · [Arithmetic and combinatorial checks](checks.py) · [Reference output](checks.txt)

This supplement uses the same equal-mass, energy −1 subsystem as *Reversible flights in the equal-mass three-body problem*, Parts I and II. Read it alongside [Part I, §6](../first/BrakeI.pdf#page=10), [Part II, Lemma 2.1 and §§3–6](../second/BrakeII.pdf#page=4) and the [eight-flight certificate](../flights/README.md). The claims are deductions from the finite inequalities and the physical realization arguments of those papers. The proofs introduce no new trajectory integrations.

## Main statements

* For all sufficiently large integers $d$, at exactly $7d$ syzygies between consecutive brakes, the lower bound on the number of **different least labelled periods** increases from $2^{d/4-o(d)}$ to $2^{(1/4+\epsilon)d}$ for some positive $\epsilon$, retaining the growing short-word constraints from Part II. Theorem 2.2 also treats prescribed weights. The proof does not give a useful numerical size for the gain or a practical starting threshold. Existing finite counts from Part II stand unchanged.
* For the same subsystem, let $M(T)$ count physical brake classes with least labelled period at most $T$ and let $h$ be the entropy of the reduced flow per unit physical time. The count of different least-period values eventually exceeds $M(T)^{1/2+\epsilon}$ for some positive $\epsilon$. Its lower exponential rate per unit time exceeds $h/4$.
* A single zero $s$ of the pressure function gives the Hausdorff dimensions of the Cantor set of limiting period differences and the brake sets at ordinary Y markers. The reduced Y return set has dimension $2s$ and its reduced flow has dimension $1+2s$. These statements concern the specified subsystem. No conclusion is drawn about the area of the entire closure of periodic brake launches.
* For even $d$ and even prescribed weights with an interior limiting proportion, the normalized differences in Theorem 4.1 converge to a Cantor set avoiding zero. The physical scale is determined by the larger stable multiplier of a single return. These signed differences compare specified pairs with common symbolic statistics. They do not count nearest-neighbour spacings in the ordered spectrum.

## Proof guide

| File | Purpose |
| --- | --- |
| [Distortion](Distortion.tex) | Common-word scales from the response of terminal momentum to a change of outer data |
| [Entropy gain](Gain.tex) | A finite entropy inequality and its specialization to three endings of a brake trip |
| [Physical time](Time.tex) | Transfer of the strict gain to the stopping partition of Part I |
| [Pressure](Pressure.tex) | Exact dimension and regularity of the limiting difference set |
| [Section geometry](Geometry.tex) | Comparison of response, brake shape and reduced phase metrics |
| [Return derivative](Multiplier.tex) | Intrinsic interpretation of the pressure by physical section derivatives |
| [Magnification](Zoom.tex) | Common-table finite approximants and the limiting profile under a growing matching depth |

## Reproduction

Run from this directory with Python 3.10 or newer and a LaTeX system.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -IB checks.py
tectonic Response.tex
~~~

The Python controls exercise the widened cone constant, period-bin width, endpoint truncation parities, common symbolic count tables and the resampling rule on a nonuniform test distribution. The geometric and entropy proofs are in the text. A complete physical check also requires the two original papers and the eight-flight program under their stated arithmetic assumptions. The new arguments have no proof-assistant certification. No claim of external peer review or priority is made.
