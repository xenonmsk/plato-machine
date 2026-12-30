# Eight high vertices in optimal triangle covers

This research note establishes h≥8 in each optimal triangle cover of a vertex-minimal K4-free induced nonpayer. The unrestricted Erdős problem 151 remains open. See High.pdf and High.md for exact assumptions, the all-order proof, and its dependencies. The no-low case follows from the earlier triangle-cover result. Section 3 also includes its own finite verification. Run `python3 -IB CHECK-EMPTY.py` with Python 3.10 or later. The columns give the order, the number of isomorphism classes and the number of labelled graphs.

Run `python3 -IB CHECK.py` for an independent finite control suite. This checks actual colourings, physical lifts, option contractions, and adverse examples; it does not replace the arbitrary-order proof. Compare output to controls.txt, and verify files with `sha256sum -c SHA256SUMS`.
