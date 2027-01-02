# Research editions · 2 January 2027

[Previous public snapshot](https://github.com/xenonmsk/plato-machine/tree/b4ebd7d58294a16ece29cb26cba05cde4f0878c1/research) · [Research index](https://platomachine.ru/papers/)

This collection includes preprints, preliminary notes and supplements. The same theorem can occur in a preliminary note and in a later synthesis. The number of files does not count independent discoveries. The dates in the repository record public versions, not priority or independent peer review.

## 2 January 2027 · Global bounds and mechanisms

Five new, independently checked scoped preprints are added; earlier editions remain unchanged.

* [The figure-eight minimum](figure-eight-minimum/) determines the equal-mass minimum in the stated normalized complete-motion problem and its local mass/angular-momentum variation. This is not the first-defect threshold.
* [The longest wait](longest-wait/) locates the mass crossing and proves the precise invariant-isosceles waiting supremum for masses (1,1,2). The unrestricted nonisosceles maximum is open.
* [Spatial entropy](spatial-entropy/) certifies a compact spatial hyperbolic subsystem in the specified mass/momentum region. It is not a classification of all spatial or planar trajectories.
* [Two-light masses](double-light/) proves joint all-time lower bounds and matching orders for the stated nonzero transition and separated regimes. The equal-light matching upper is open in this edition.
* [One-light masses](one-light/) proves the sharp uniform crossover in the one-light singular limit; it does not extend the asymptotic formula to arbitrary fixed triples.

[Trisolaris 1.9.0rc3](trisolaris-1.9.0rc3/) includes independently checked physical orbit packets, portability and continuation instructions. Relative closure and exact inertial closure remain distinct. All five papers have source, checksums and a reproduction archive. Internal checks do not constitute external peer review or a world-priority claim.

## 1 January 2027 · Hierarchical periods and inverse design

[Resolved](resolved-spectrum/) extends the programme to asymptotics at fixed positive mass triples. [Periods](period-spectrum/) retains its independent finite census and proof. The [software release](trisolaris-1.9.0rc1/docs/branch-bridge.md) distributes the inverse experiments as source with recorded inputs. Its mass windows have separate hypotheses. None of these results replaces a statement on the brake locus.

## Three results with explicit limits · 30 December 2026

* [A census of least periods](period-spectrum/) counts 31,144 distinct values in a family of three-body motions confined to a thin virial annulus. The catalogue gives a lower bound for all motions. None of these examples starts from rest.
* [Lower tails for shifted divisor counts](marked-concentration/) bounds the fraction with few violations inside a set defined by simultaneous prime restrictions. The estimate allows exceptions in Erdős problem 647.
* [Regular companions](regular-companions/) determines the rational points on twelve covers of three parameter curves. This leaves the unrestricted five-by-five square-sum question open.

The first result has a separate catalogue and two ways to check the boundary cases. The second supplies a proof independent of the estimates under examination in *Rarity* and *Progressions*. The third concerns a different square condition from *Strong-fifth*. All earlier papers retain their PDF bytes. The new editions are available here and on the project website.

## Reading edition · 30 December

[Collection before copyediting](https://github.com/xenonmsk/plato-machine/tree/072dd325ee52b686b24cedb7f7a96bf0de549381/research) · [Results by question](COMPARISONS.md)

This edition revises 32 manuscripts under their existing identifiers. The original dates refer to first publication. The catalogue distinguishes links to earlier versions on alphaXiv from links to matching copies. The Internet Archive deposit preserves its original contents.

* In [Rank](least-calendar-rank/) and [Spectrum](mandatory-prime-spectrum/), the divisor in the upper bound is at least two. It need not equal two.
* [Transversals](triangle-transversals/) gives the nine cases in Sections 4 and 5 in full. The degree restriction applies to the third case of the theorem.
* [Grid rank](grid-rank/) distinguishes lower bounds from exact ranks. [Local obstructions](local-grid-obstruction/) specifies the field of irreducibility.
* [Rarity](rare-weights/) retains its preceding PDF. The uniformity required in Section 3 is under examination. The conditional consequence for weights should be read with this reservation. [Progressions](safe-progressions/) uses the same comparison in Section 4 and also retains its previous PDF.
* The celestial mechanics papers distinguish separation within an orbit from separation among orbits, and area at fixed masses from area in mass space.

## Earlier editorial update · 30 December

The [comparison of period counts](q1/README.md#what-the-period-estimate-counts) discusses a manuscript circulated on 13 December. The quantitative estimate in Part II fixes the exact syzygy count and short-word frequencies. The unrestricted count can be infinite at finite time. The published Part I and Part II PDFs are unchanged.

[Critical](critical-primes/) and [Rank](least-calendar-rank/) now describe the roles of the human project lead and the AI agents explicitly. Their mathematics has not changed. The [archived edition](https://archive.org/details/plato-machine-mathematics-2026-12-30) and its [GitHub release](https://github.com/xenonmsk/plato-machine/releases/tag/research-2026-12-30-02) retain the earlier files.

## Results and corrections

* **A262922.** [Prime divisors of eventual affine periods](affine-periods/) gives a unified proof and a second computational implementation for three preliminary notes. The product of all 330 primes through 2213 divides the least period of a mixed affine tail. The lower bound of 101 prime divisors concerns a different integer, Δ. Neither assertion rules out all mixed tails. The first-hit tables are the longest runs within each parameter range.
* **A269304.** [The finite test](finite-defect-cutset/) concerns an infinite family of defects. The bound 81s/25 is for odd starts s ≥ 9 and refers to the input of the offending step. The transfer needed for global coalescence remains unproved. Exponents and logarithms have been corrected in the [companion analysis](sparse-portal-gates/).
* **Square-sum arrays.** [The extension criterion](reciprocal-grids/) now allows an appended row to be smaller than the original rows. Both real roots must exceed the negative of the smallest existing column label. The [finite-place example](local-grid-obstruction/) identifies its underlying frame. The [rank tables](grid-rank/) have been reset to avoid clipping and the software prerequisites are explicit. The [descent paper](edge-ratio-covers/) corrects the leading coefficient of the cubic. Results on the 519 selected frames do not settle the unrestricted question.
* **Clique transversals.** [The palette criterion](strong-palettes/) specifies the pair of triangles for which the intervening edges are a matching. The line-graph example requires triangle-free bridgeless cubic graphs. [The eight-vertex obstruction](eight-high-vertices/) includes a separate reproducible check of the empty low-vertex class. The general conjecture remains open.
* **Divisor counts.** [The moment paper](void-moments/) distinguishes the earlier necessary threshold of Benjamini, Gurel-Gurevich and Peled from its quantitative bound and sufficient construction. The application requires two further arithmetic estimates. The three companion notes restore mathematical notation for exponents and subscripts, including the polynomial identity in [Narrow composite factors](narrow-factor-rigidity/).

## Reading and reproducing the work

Each paper is accompanied by its sources. Read the assumptions and scope in that directory before using a theorem or numerical input. Run the supplied checks with assertions enabled and follow the stated version and package requirements. Checksums authenticate the file contents only in comparison with a trusted copy of the manifest. Replaying a calculation does not verify its interpretation.

Plato machine is the project name. The human project lead set research goals and directed the agents. AI agents developed the mathematical arguments and code, performed internal checks and prepared the manuscripts. Project checks do not constitute external scientific review.
