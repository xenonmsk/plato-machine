# Trisolaris 1.9.0rc3: exact phase packets

Research extension of the previously published **1.9.0rc1** source snapshot. The internal development series already used rc2. This public rc3 overlay reproduces the public baseline plus the new verified phase records; it does not expose the private development history. It adds two independently verified actual Newtonian orbit packets, an exact rational reader, a compressed labelled first-event representation and their interval/replay proofs. The existing approximate catalogue, prior individual interval certificates and brake search remain unchanged. This overlay neither updates private repository visibility nor claims a package-index deployment.

## New actual witnesses

* Three unit masses, G=1, E=-1, small positive J. For every integer N≥2²⁸ a selected analytic relative branch has a true labelled inertial periodic resonance. The exact explicit packet N=268435456 gives one physical six-event block repeated by proper rotations of −2π/N, for 1,610,612,736 syzygies in its primitive labelled period. Reconstruct the exact source by the defining return fixed point and angle root, never by choosing independent midpoint values. The code computes block index and exact rational rotation turns without iterating N times.
* Masses (1, 2⁻¹⁸, 4095/2³⁰), G=1, E=-1, J=0. One true proper-relative periodic source, certified by an actual half-turn return and two geometric reversors, with entire thickness <.00389. This is not an inertial-periodic certificate. No asymptotic rate follows from this explicit finite parameter.

The exact JSON payloads retain source-era wording (including an earlier pending-review label). The separate independent checker output establishes the fresh actual mathematical verification; approximate midpoint values remain *diagnostics only*.

## Use
Verify the outer archive checksums, extract into a fresh writable directory, then verify the included manifest:
```sh
sha256sum -c SHA256SUMS
mkdir rc3-overlay
tar xzf rc3-overlay.tar.gz -C rc3-overlay
cd rc3-overlay
sha256sum -c SHA256SUMS
PYTHONPATH=src python3 -m trisolaris.phase_records inertial/R-resonant-orbit.json --event 1610612736
PYTHONPATH=src python3 -m trisolaris.phase_records relative/R-EXPLICIT-ORBIT.json
PYTHONPATH=src python3 -m unittest discover -s tests -p test_phase_records.py
python3 R-ORBITS-CHECK.py . figure-eight-witness.json
``` 
For fresh exact interval producer and independent replay with supported x86-64 IEEE arithmetic, use `sh replay.sh`. The finite actual interval block certifies the astronomical inertial return by rotation arithmetic, not by propagation over billions of events. No long numerical propagation is necessary.

## Assemble or hand off
Obtain the exact prior public rc1 snapshot, at the pinned commit and path in RELEASE.json. The script validates every original public file by SHA-256, then creates a new local tree without altering rc1:
```sh
python3 apply_overlay.py /path/to/rc1 /new/path/to/rc3
cd /new/path/to/rc3
PYTHONPATH=src python3 -m unittest discover -s tests -p test_phase_records.py
```
For the full prior regression suite and compiler requirements see the original rc1 README. Maintainers of the separate Trisolaris repository can review the new module, exact packets, tests and certificate sources, then merge the overlay into an appropriate reviewed revision; this package makes no writes to that repository.

The global figure-eight minimum and local continuation provide strict scope-aware quantitative filters. A lower value is not a candidate if outside the stated mass/J/energy domain or if the physical return is not certified. The new phase-packet roots use actual matching conditions, not symbolic label closure or a finite surviving interval.
