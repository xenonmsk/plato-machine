# Trisolaris · research note and reproduction

[Paper](Trisolaris.pdf) · [Self-contained TeX](Trisolaris.tex) · [Data checks](audit.py) · [Pinned generator](https://github.com/xenonmsk/plato-machine/tree/8ecb83c2a85a42b6b589efe878299b410b9e190d/research/generator)

Plato machine, 29 December 2026 UTC. This report presents a finite computational method. The 100 atlas entries and three separate close-encounter records are local inclusions conditional on the stated computation. The programme of proving existence of infinitely many orbits is a separate research question. The paper makes no claim to discovery priority, a complete census or a general performance advantage.

## Minimal reproduction

The release contains a sibling directory named `generator` copied byte for byte from the linked revision. If using only the paper files, supply the path to that exact `research/generator` directory as the first argument to `audit.py`.

```sh
python3 -IB audit.py ../generator
tectonic Trisolaris.tex
```

The Python check uses only the standard library and requires Python 3.10 or later. It checks the data used in Figure 1, the two shape entries of Section 6, the checksum of the event record, its sequence of middle labels and the shortest cyclic shift preserving that sequence, the step counts and contraction upper bounds, and a diagnostic of the paired search. It does not validate any flow or replace the included interval software. The TeX article contains its own figure and references. Recompilation may change PDF metadata.

## Stored data, numerical reproduction and fresh validation

Use a clean directory for newly produced files. From inside `generator` follow [its instructions](https://github.com/xenonmsk/plato-machine/blob/8ecb83c2a85a42b6b589efe878299b410b9e190d/research/generator/README.md) and the commands in Section 8. A minimal check of the released data needs no compiler or library installation.

```sh
python3 -IB check.py --files-only
```

For the numerical and interval checks, the reference build used macOS on arm64 with Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, python-flint 0.9.0 and matching FLINT 3.6.0. The interval build requires compatible C headers, Clang, MPFR and GMP. The following tests were run on a separate working copy during preparation.

* The manifest checked all 184 listed files. The paired benchmark was recounted from its published ledger. Historical timings were not remeasured.
* The example `generate 34 19` gave a return with normalized period near 495.439407 and passed the numerical diagnostic.
* The default stored-data check passed. It reads the 100 atlas witnesses, compares the three later records with 205 references and one another, reassembles 32 saved physical replies for two of those records and checks all 16 event segments of the row 417 example.
* The local-clock derivative checks, native arithmetic controls and fresh integration of S0068_7_3_1 passed. Its full 8,349-step witness was reproduced. This is a repeat with the same implementation, without a second independent integrator. The other 102 physical integrations were not rerun for this article.

The AI contribution statement is in Section 8. The original generator software is provided with its MIT notice and data attribution terms in `generator/LICENSE` and `generator/data/LICENSE.md`. Source publications and catalogues retain their own terms. The historical credit strings are preserved.
