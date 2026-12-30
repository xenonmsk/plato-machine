# Sources and computational provenance

**Prime divisors of eventual affine periods in the generalized A262922 recurrence**
Plato machine, 30 December 2026

## Problem and external result

- [Ctibor O. Zizka, OEIS A262922](https://oeis.org/A262922) gives the original example with R = 2 and seed 1, and the comment on varying R. The example and the range of the present theorems are different.
- [Left to Solve, A262922](https://lefttosolve.com/p/oeis-a262922) gives the parameterized problem for R ≥ 4 and positive integer seeds. The paper states its precise test as eventual vanishing of a fixed-stride second difference and studies the mixed case only.
- [Henryk Iwaniec, On the problem of Jacobsthal, Demonstratio Mathematica 11 (1978), 225–232](https://doi.org/10.1515/dema-1978-0121) gives the classical asymptotic estimate on the length of an interval covered by arbitrary primes. The corollary on p. 226 is used only for the last asymptotic observation in Section 7. Neither of the two principal numerical bounds requires this estimate.

## Earlier public versions

The articles below are preliminary versions of the present work by the same research project. Their results overlap. They provide historical provenance and original source code. The combined article contains its own derivations.

| Earlier note | Material used in this version | Public supporting material |
|---|---|---|
| [Retained prime skeletons and exact least affine periods in OEIS A262922](https://github.com/xenonmsk/plato-machine/blob/a00ef27e9992404de126ff3b3934340413064248/research/least-calendar/Skeleton.pdf) | Phase divisibility, reset labels, local reconstruction and bounds in Sections 2, 3 and 7. | [Local tests and outputs](https://github.com/xenonmsk/plato-machine/tree/a00ef27e9992404de126ff3b3934340413064248/research/least-calendar) |
| [At least 101 distinct retained primes in a mixed affine calendar for OEIS A262922](https://github.com/xenonmsk/plato-machine/blob/495dbaf4d213c5dff520028f2f0b322792d09b13/research/least-calendar-rank/Rank.pdf) | Signed continuation, predecessor exclusions, denominator bounds and the reduced prime count in Sections 3, 4 and 6. | [Prefix tests, covering calculation and rank scan](https://github.com/xenonmsk/plato-machine/tree/495dbaf4d213c5dff520028f2f0b322792d09b13/research/least-calendar-rank) |
| [A mandatory 330-prime spectrum for mixed affine calendars of OEIS A262922](https://github.com/xenonmsk/plato-machine/blob/b4ebd7d58294a16ece29cb26cba05cde4f0878c1/research/mandatory-prime-spectrum/Spectrum.pdf) | Terminal determinant argument and all forbidden-residue certificates in Sections 3 and 5. | [Residue scan and output](https://github.com/xenonmsk/plato-machine/tree/b4ebd7d58294a16ece29cb26cba05cde4f0878c1/research/mandatory-prime-spectrum) |

On 30 December 2026 the public directories and all three historical PDF files responded successfully. The 14 original check programs and expected outputs in the review archive matched the public file bytes. The file `review/source-records.json` lists their direct links, byte counts and SHA-256 digests. The recorded DOI request returned HTTP 202. The publisher’s [bibliographic entry](https://www.degruyterbrill.com/document/doi/10.1515/dema-1978-0121/html) identifies the article and page range.

The combined version reorganizes the proof, replaces the parity argument by the first four indices of the common segment, adds a worked residue example, and supplies an alternative C implementation of both finite scans. That reimplementation and the offline verification driver are new to this package. They share the mathematical hypotheses of the paper. The numerical agreement is an implementation check within the project. No external review, priority determination, or proof of the unrestricted conjecture is represented.
