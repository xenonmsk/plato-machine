# Thin motions near the one-light mass limit

[Preprint](OneLight.pdf) · [LaTeX source](OneLight.tex) · [Reproduction archive](reproduction.tar.gz) · [Checksums](SHA256SUMS)

**Scope.** Uniform sharp asymptotic law for actual complete planar collision-free Newtonian motions of masses (A,B,μ), with positive heavy masses in a fixed compact rectangle, zero angular momentum and energy -1. There is a genuine relative-periodic upper and an attained complete-motion raw-defect minimum. No finite-μ sharp coefficient or inertial-periodicity theorem.

Extract the full proof dependency and rational check archive:
```sh
sha256sum -c SHA256SUMS
mkdir one-light-proof
tar xzf reproduction.tar.gz -C one-light-proof
cd one-light-proof
sha256sum -c SHA256SUMS
python3 OCTUPOLE-CHECK.py > fresh.txt
cmp fresh.txt OCTUPOLE-CHECK.txt
```
Read the included README.md for the full chronological proof map. The analytical result does not rely on a finite numerical orbit search.
