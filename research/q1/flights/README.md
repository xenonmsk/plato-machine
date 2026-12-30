# Eight flights for the equal-mass brake problem

This directory contains the eight shooting witnesses and a self-contained replay of the numerical lemma used in the construction and least-period spectrum arguments. Each witness covers a **full four-dimensional product of shape rectangles**. The [lemma and proof](LEMMA.md) connect the finite tests to Newtonian motion, the action and the Poincaré maps.

## Run

Use Python 3.9+ and a C++17 compiler with IEEE 754 binary64 evaluation. The default is Clang. Run from this directory or pass the path to `run.py` from another directory. There are no Python package dependencies or downloads. The supplied data are trial nodes for multiple shooting. The program recomputes every required interval bound. The driver compiles in a fresh temporary directory and checks the original input and source bytes against [SHA256SUMS](SHA256SUMS).

```sh
python3 -IB run.py
python3 -IB run.py --controls
python3 -IB run.py --alternate
python3 -IB run.py --sanitize
```

The first command suffices to repeat all positive mathematical tests. The remaining commands also repeat those tests. Each invocation builds afresh and runs sequentially. The second includes fault injection. The third uses the library's adjacent floating-point operation and reverses the summation order in the generic product convolution only. The specialized squared-norm and conjugate-force loops keep their original order. The last enables the compiler's undefined-behavior sanitizer if installed. Flags may be combined. Use `--cxx g++` for a compatible GNU compiler. The explicit compiler options are printed and the driver ignores shell CXXFLAGS.

Require **exit status zero** and the final line `eight-flight replay passed`. Any rejection, crash, incomplete output or unsupported compiler leaves the calculation unverified. The driver's last line follows all supplementary tests when requested. The C++ line `validated` alone precedes the file controls. Decimal displays are diagnostics. Acceptance uses the in-memory interval endpoints and strict inequalities. Reproducing the final printed digit of every intermediate bound is unnecessary.

The files [default.txt](replay/default.txt) and [alternate.txt](replay/alternate.txt) show complete sample outputs on arm64 with Apple Clang 17. They used `--controls` and `--alternate --sanitize --controls`, respectively. Both passed the affine section example and rejected 37 negative controls, including all four reversed spectral comparisons and 15 changes to the input or its readback. Neither output file is read during verification. On a Linux AArch64 guest GNU C++ 13.2.0 also passed all eight flights, 15,616 tubes and the same 37 negative controls per run. See [GNU default](replay/gnu-default.txt) and [GNU nextafter](replay/gnu-alternate.txt). The GNU variant used `--alternate --controls` without the sanitizer, which was used on the second Clang run. Cross-compiler agreement tests the implementation and build assumptions. Both compilers run the same algorithm.

## What is checked

| Quantity | Required result |
|---|---|
| Sheets and coverage | 8 sheets, each with 123 nodes, 989 equations and 4 external parameters. Taylor order 21. The two symbols have 1464 and 2440 substeps per sheet, giving 15,616 in total. |
| Normalized shooting inclusion and contraction | Below 0.844 and 0.058 respectively |
| Physical time, symbol 0 | Strictly between 9.41733205 and 9.41733215 |
| Physical time, symbol 1 | Strictly between 9.41735041 and 9.41735051 |
| All mutual distances | Above 0.000054822 throughout each flight |
| Endpoints | Unique canonical ordering, all distances above 1.4 and all speeds below 0.001. Each section momentum component has magnitude below 0.0001. |
| Slow markers | On the first and last tubes all Cartesian velocity components have magnitude below 1/32. On every intermediate tube at least one has magnitude above 1/256. |
| Syzygies | Two monitors agree on exactly seven transverse crossings per leg and all middle labels. The Y-based packets are 32132322323123 and 32132122123123. |
| Gluing | 80 strict face signs, margin above 2.11118 × 10⁻⁹. In 40 direct row tests the gap exceeds 2.27 × 10⁻⁹ and the diagonal is below 62. |
| One-leg action Hessian | All 32 weighted Gershgorin intervals lie strictly inside (1.1365, 32.115). Coupling is below 0.042508952, hence below 1/23. |
| Event derivative | Regular-time derivative of dilation below −2.9. Forward and reverse weighted norms below 1,432,674 and 36,082,231. |
| Spectral comparisons | Every sheet meets the block bounds and all four ordered pairs meet the signed terminal momentum estimates in [the lemma](LEMMA.md#spectral-comparisons). |

The [face test in cert.cpp](cert.cpp#L192) requires the lower endpoint to exceed **both** $2^{-29}$ and $211118/10^{14}$. The latter is the stricter test. The recorded [default](replay/default.txt#L77) and [alternate](replay/alternate.txt#L77) minima are approximately $2.11118343022465\times10^{-9}$ and $2.11118343022471\times10^{-9}$. The claim about a strict sign uses the interval endpoints. The difference between these diagnostics and the acceptance threshold is not an error bound for another integration method.

## How to inspect the calculation

1. [run.py](run.py) authenticates the local files against a fixed list and constructs the expected binary64 words using integer arithmetic. A manifest detects mismatches against the supplied bytes. It does not authenticate authorship.
2. [cert.cpp](cert.cpp) reads [the eight witnesses](data/), checks every floating input against those words and verifies common rectangles, charts, endpoint bounds, labels, times, curvature and all gluing cases.
3. [validate.hpp](validate.hpp) implements intervals, the regularized field, first variations, closed Picard tubes, Taylor steps, event tests and the slow-marker test.
4. [proof.hpp](proof.hpp) forms the multiple-shooting residual and its interval partial derivatives, computes a candidate preconditioner and checks every contraction row. The same fresh jets yield both passage derivative estimates, including the last time correction.
5. [spectrum.hpp](spectrum.hpp) verifies the extra Hessian inequalities and compares terminal covectors in each ordered pair at fixed Y.
6. [controls.hpp](controls.hpp) tests an exactly soluble affine moving section and rejects incorrect arithmetic modes, invalid event directions, unresolved middle labels, both threshold equalities, incorrect timing, curvature, faces, shared data and all four reversed comparisons. The driver also tests rejection of a fast-math build and of deliberately altered temporary copies of the witness files.

The affine control was also challenged in isolated test builds by reversing the minus sign in the event correction, omitting the correction, and multiplying its second term by 12. The unmodified example passed. Each altered expression failed the exact affine comparison. These three source mutations are separate from the 37 built-in rejection tests.

## Scope and trust

A successful replay supplies finite interval inequalities. Their mathematical consequences use the proof in [LEMMA.md](LEMMA.md), including physical continuation, the action one-form and symplecticity. The replay is a computer-assisted argument. The two profiles share the Taylor integration and shooting implementation. Part I checks geometry and time separately, conditional on matched shooting zeros. These checks do not reproduce the shooting or prove the full eight-family computation in a proof assistant. The construction of long words and the counting of distinct least periods are separate arguments. The narrow windows certified here apply to the entire outer boxes.

The calculation uses standard C++ and Python libraries. Numerical reliability assumes correct compilation, IEEE binary64 operations and square root, round to nearest with ties to even, gradual underflow, no fused contraction or reassociation, and the usual floating-point environment. See [arithmetic details](LEMMA.md#arithmetic-and-file-format). Run the program under those conditions even if a different build appears to produce the same text.

The search was inspired by the free-fall catalogue of Hristov, Hristova, Dmitrašinović and Tanikawa ([arXiv:2308.16159](https://arxiv.org/abs/2308.16159)). Only the new multiple-shooting witnesses are included. No catalogue row or orbit identification is an input to the proof.
