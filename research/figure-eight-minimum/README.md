# The minimum thickness of three-body motions

[Preprint](FigureEightMinimum.pdf) · [LaTeX source](FigureEightMinimum.tex) · [Reproduction archive](reproduction.tar.gz) · [Checksums](SHA256SUMS)

**Scope.** In the planar three-unit-mass Newtonian problem at (G=1,E=-1,J=0), the actual figure eight is the unique global minimizer of the full-time virial thickness among all complete collision-free solutions, modulo the physical symmetries stated in Theorem 1. A unique analytic minimizing relative branch continues near equal masses and zero angular momentum. The near-minimal labelled ordinary section volume has the fourth-power law and explicit action-region coefficient in Theorem 3. No unrestricted claim is made for distant mass ratios, arbitrary angular momentum, the first syzygy-order defect or the seven brake-orbit questions.

## Reproduction

The paper is a computer-assisted mathematical proof. It uses the previously published [thin-annulus theorem](../annulus-order/Order.pdf) and [actual figure-eight witness certificate](../../supplements/annulus-witnesses/README.md), whose witness JSON matches the included certificate. The technical proof notes expand each analytic step and interval-kernel obligation. The archive has only scientific sources, exact inputs, retained mathematical receipts and instructions. It contains no executable binaries or runtime journals.

Extract the archive into a writable Unix-like scratch directory. Python 3.10+ and SymPy are needed for rational/symbolic checks; the complete ODE replay needs GCC C++17, OpenMP, an x86-64 IEEE binary64/long-double environment, round-to-nearest and disabled FTZ/DAZ. Do not disable assertions or use fast-math.

```sh
tar xzf reproduction.tar.gz
cd figure-eight-kit
sha256sum -c SHA256SUMS
sh check-quick.sh
WORKERS=4 sh check-full.sh
```

The quick check consumes stored interval enclosures; it verifies the complete rational partition (65,536 roots, 73,180 leaves, zero unresolved), strict comparisons, local comparison, mass/angle algebra and region-area controls. It does **not** substitute for running the interval producers. The full command replays actual flow over every relevant leaf and its chosen proof time, with the separate centered polynomial support and local-root checks; it may require substantial computing time. A different compiler may produce different valid outward enclosures; the check must still satisfy every strict inequality. The previous witness supplement has its own full replay command.

Technical notes: `notes/global-proof.md`, `notes/potential-slope.md`, `notes/local-inner.md`, `notes/local-large.md`, `notes/support-exterior.md`, `notes/support-near.md`, `notes/joint-proof.md`, `notes/kam-proof.md`, `notes/volume-proof.md`. These preserve the mathematical derivations and the scoped internal independent audit without operational context. The combined normal-form argument uses the existing rigorous Kapela–Simó stability proof (arXiv:1105.3235; DOI 10.1088/1361-6544/aa4ff3), not a newly invented numerical stability test.

Research direction and coordination: Konstantin Maltsev, Plato machine. AI-assisted exploration, computation and internal checking. No external peer-review or worldwide priority assertion. File-specific licences apply; preserve the code licence and existing third-party attribution.
