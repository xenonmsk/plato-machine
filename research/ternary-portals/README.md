# Directed binary carries and restricted ternary descent for OEIS A269304

This note gives a conditional reduction for the original recurrence, not a proof of the conjecture. The exact guards, scope and remaining proof obligation are in Portals.md and Portals.pdf.

Run `python3 CHECK.py` to reproduce the finite controls in controls.txt. These controls are not used in place of the unbounded algebraic argument. Verify the release files with `sha256sum -c SHA256SUMS`.

Editorial revision of 30 December 2026. The oddness condition in Section 2 applies to the input x, with x greater than one and E(x) equal to zero.
