# A finite hierarchical defect cutset for the OEIS A269304 iteration

30 December 2026. Analytic preprint, independently checked within the project; not externally peer reviewed.

[Manuscript](Cutset.pdf) ([Markdown](Cutset.md), [LaTeX](Cutset.tex)). Every actual odd ray meets a decidable defect family within a proved multiplicative origin bound. The original common-tail conjecture is equivalent to the directed F-root implication, which remains open.

Reproduce the exact arithmetic controls (standard Python 3, no dependencies):
```sh
python3 -B CHECK-RAYS.py
python3 -B CHECK-BOUNDS.py
```
Compare with ray-controls.json and bound-controls.txt. The finite controls check arithmetic/hierarchy, not the unbounded theorem by enumeration.
