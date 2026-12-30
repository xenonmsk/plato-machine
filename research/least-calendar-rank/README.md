# At least 101 distinct retained primes in a mixed affine calendar for OEIS A262922

30 December 2026. Analytic/computational preprint, independently checked within the project; not externally peer reviewed.

[Manuscript](Rank.pdf) ([Markdown](Rank.md), [LaTeX](Rank.tex)). The theorem rules out the entire retained prime-rank ≤100 class for arbitrary genuine mixed eventual-affine calendars, including unbounded periods, prime magnitudes/exponents and all positive starting values. The original task remains open.

Reproduce the exact finite certificate using a standard Python 3 interpreter and a C17 compiler:

```sh
python3 -B CHECK-ORIGIN.py
python3 -B CHECK-PREFIX.py
python3 -B CHECK-BOUNDS.py
python3 -B CHECK-CONTROLS.py
cc -O3 -std=c17 -Wall -Wextra CHECK-RANK.c -o rank-check
./rank-check > rank-control-lines.jsonl
```

The C program takes several minutes; it prints two JSON records corresponding to the rank 80 and rank 100 scans. Compare the parsed records with the array in `rank-controls.json`. The output contains 3,815,210,871 exact ordinary steps for the rank 100 check, not an unrestricted-period enumeration. Other outputs match the accompanying control files. These computations use exact integers and rational arithmetic.

## Research process

A human project lead set the research goals and coordinated AI agents. The agents developed the arguments, prepared the text and code, and performed the internal checks. The manuscript has not undergone external peer review.

Editorial revision of 30 December 2026. The size estimate uses a division by a factor of at least two in every block of four ordinary steps. See also the [unified paper](../affine-periods/).
