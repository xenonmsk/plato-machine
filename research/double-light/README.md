# Reproduction supplement: Thin motions near the two-light mass limit

The paper's statements concern genuine complete planar Newtonian motions of fixed positive masses, energy -1 and zero angular momentum. The mathematical proofs in this archive are comprehensive, chronological dependencies; earlier lower estimates are superseded by the stronger canonical cubic-root result in canonical/Independent-proof.md and Canonical-joint-lower.md. Earlier notes explicitly retaining open questions should not be read as the final scope: the manuscript states the combined verified results. There is still no matched quantitative upper at exact comparative equality.

## Proof map

* compactness-and-separated: actual all-phase compactness, marked threshold continuity, the separated first-order coefficient and the exact positive Fourier series. The separate one-light singular crossover note is a mathematical dependency/context, not a theorem asserted by the two-light manuscript.
* joint-analytic: the true equal and near-equal circular limit, two-conjunction lower, joint separated sharp coefficient, first joint upper and the qualitative attained minimum.
* canonical: stronger equal and joint cubic-root bounds, the actual compensated transition upper, independent exact algebra and mathematical review. The two auxiliary compact-normal opposition maps are included only as adverse mechanisms, not positive orbit evidence.
* resonance: exact fixed 9:8 Melnikov clearance and signs, and the general analytic pole proof for arbitrarily large fixed even denominators. No numerical growing-denominator extrapolation.
* explicit: the actual unique positive-mass transition orbit source root, 495 interval steps, exact root and cap consumer. The original source packet's historical review-pending wording is unchanged; the actual certificate was subsequently independently reproduced. Its component midpoints are not exact source states.

## Quick exact tests
From the extracted directory:
```sh
sha256sum -c SHA256SUMS
(cd compactness-and-separated && python3 Double-Light-Coefficient.py > fresh.log && cmp fresh.log Double-Light-Coefficient.log)
(cd canonical && node R-ALGEBRA.js > fresh.log && cmp fresh.log R-ALGEBRA.log)
(cd explicit && python3 explicit-check.py R-tight.log fresh.json > fresh-check.log && cmp fresh.json R-EXPLICIT-ORBIT.json && cmp fresh-check.log R-explicit-check.log)
```
The last check consumes the stored interval enclosures. The independent physical packet check is also provided in the Trisolaris generator research extension.

## Fresh interval producer replays
Use x86-64 Linux, GCC C++17 and IEEE arithmetic with the checked rounding and flush controls, no fast-math:
```sh
cd resonance
g++ -O3 -std=c++17 -frounding-math -ffp-contract=off -fno-fast-math melnikov_interval.cpp -o melnikov_interval
./melnikov_interval cover > fresh-cover.log
./melnikov_interval quad 2 .002 > fresh-quad.log
cmp fresh-cover.log melnikov-cover.log
cmp fresh-quad.log melnikov-quad.log
cd ../explicit
g++ -std=c++17 -O2 -fno-fast-math -ffp-contract=off ExplicitHalfTurnTight.cpp -o explicit-tight
./explicit-tight 32 > fresh-tight.log
cmp fresh-tight.log R-tight.log
python3 explicit-check.py fresh-tight.log fresh.json > fresh-check.log
cmp fresh.json R-EXPLICIT-ORBIT.json
cmp fresh-check.log R-explicit-check.log
```
The asymptotic statements are analytical, not inferred from these exact finite controls. Read the full physical, compactness, singular force and endpoint-degree estimates in the mathematical notes.
