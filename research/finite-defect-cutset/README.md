# A finite test for unavoidable projection defects in OEIS A269304

30 December 2026. Analytic preprint, independently checked within the project; not externally peer reviewed.

[Manuscript](Cutset.pdf) ([Markdown](Cutset.md), [LaTeX](Cutset.tex)). For each odd start s ≥ 9, the ray meets an infinite, decidable family of projection defects at a value no greater than 81s/25. The original common-tail conjecture is equivalent to the directed F-root implication, which remains open.

Reproduce the exact arithmetic controls (standard Python 3, no dependencies):
```sh
python3 -B CHECK-RAYS.py
python3 -B CHECK-BOUNDS.py
```
Compare with ray-controls.json and bound-controls.txt. The finite controls check arithmetic/hierarchy, not the unbounded theorem by enumeration.

Editorial revision of 30 December 2026. Section 7 restates the open implication for the orbits starting at n and at its projection.
