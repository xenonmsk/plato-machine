# Joint squareclass descent on five-column square-sum frames

30 December 2026. Analytic/computational preprint, independently checked within the project; not externally peer reviewed.

[Manuscript](Covers.pdf) ([Markdown](Covers.md), [LaTeX](Covers.tex)) and exact public normalized frames. All-height joint squareclass reduction on these 519 fixed frames; five surviving cover representatives, not a census of rational points and not an unrestricted solution.

Reproduce with Python 3.10 or later and SymPy:

```sh
python3 -B CHECK-GEOMETRY.py
python3 -B CHECK-JOINT.py < FRAMES.json
```

The two outputs match geometry-controls.txt and joint-controls.json. The latter includes the complete canonical signature-certificate digest. Primality candidates from SymPy are recursively checked by exact Lucas certificates. No finite height extrapolation is used.
