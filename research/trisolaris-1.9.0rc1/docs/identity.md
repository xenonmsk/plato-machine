# Comparing two enclosed shooting roots

A new shooting run can reach a previously enclosed solution at a slightly different energy. Comparing rounded coordinates or periods cannot establish equality. The identity check maps a complete posterior enclosure to the energy of the second calculation and tests containment in its uniqueness box.

The [independent certification project by tkmt-lab](https://github.com/tkmt-lab/three-body-brake-orbit-certificates) uses equal rational centres, nested boxes and outer uniqueness to relate pairs of implementations. The test here uses the same uniqueness argument in the Trisolaris Euler chart and allows different centres and energies. It compares witnesses in this repository's format only.

## Run the comparison

From an installed checkout, test the two [close-period examples](../examples/validation/README.md).

```sh
d=examples/validation
python verification/identity.py "$d/pair.jsonl" "$d/row-1.json" "$d/row-2.json"
```

Expect `distinct`. The periods agree at six decimal places but the intervals have a gap above 3.41 × 10⁻⁸. For a separate pair of candidate files supply the first file and the two certificates, then `--other-candidates` for the second file.

The following experiment compares a candidate derived from the [velocity grid](../examples/encounters/README.md) with another obtained from the binary64 approximation of [Sofia Euler row 28](references.md#origin-of-the-seed). Use new output paths. The calculation needs the [native verification kernels](../verification/README.md#3-integrate-the-same-row-from-scratch).

```sh
d=examples/encounters
echo '{"id":"S28","vx":0.6414776117623788,"vy":0.3753470568171297,"T":66.31588374649299}' > seed28.json
trisolaris generate 7 5 --seed seed28.json -o shot28.jsonl
python verification/certify.py shot28.jsonl --method extended --workers 4 -o shot28.cert.json
python verification/identity.py "$d/candidates.jsonl" "$d/grid.cert.json" shot28.cert.json \
  --other-candidates shot28.jsonl --integrate --workers 4
```

For the reference pair the two energy values differ. Strict inclusion holds in both directions, conditional on the associated flow proofs. Other builds may select different numerical solutions. Each witness must match its own input.

To compare a generated orbit with one of the original 100, use a one-based row instead of the second certificate.

```sh
trisolaris generate 9 5 -o shot9.jsonl
python verification/certify.py shot9.jsonl -o shot9.cert.json
python verification/identity.py shot9.jsonl shot9.cert.json --catalogue-row 1
```

The default mode `assuming_stored_enclosures` runs the [local arithmetic checks](export.md#scope-of-verification) and checks input digests. For a catalogue row it checks the pinned tables and solution files. The result assumes all stored flow bounds and contraction evidence are valid. Add `--integrate` to replay **both** witnesses, including the selected catalogue row when applicable. This uses the supplied implementations and their [arithmetic assumptions](../verification/README.md#arithmetic-assumptions). Two copies of one witness do not constitute independent verification. The report includes digests to distinguish the inputs and proof records.

## Why the test works

Write λ = E₁ / E₂ for two negative energies. If q(t) solves the Newtonian equations, then λ q(t/λ³ᐟ²) solves the same equations at energy E₂. This transformation preserves the ordering of a collinear triple and the positive square-root velocity branch. Each six-coordinate [shooting node](validation.md#the-finite-problem) transforms as

```math
(a,b,u,v,t_0,t_1)\longmapsto
(\lambda a,\lambda b,u/\sqrt{\lambda},v/\sqrt{\lambda},
 \lambda^{3/2}t_0,\lambda^{3/2}t_1).
```

The shape variable is unchanged. Its derivative is multiplied by λ⁻³ᐟ², and the dilatation by √λ. Thus brakes and interior matching conditions still hold. In particular, an enclosed zero of the source system becomes a zero of the target system with the same node order and labels. If its transformed enclosure lies strictly inside the target's uniqueness box, that zero must be the one isolated by the target proof. Either direction suffices.

All shooting coordinates use the common integer denominator H = 2³⁹². Local boxes are lifted exactly from the 197-bit grid. A catalogue posterior uses its final adjusted nodes and error, while its uniqueness domain uses the original base nodes and radius. For each field the square of its positive scale factor is one of λ², 1/λ and λ³. To enclose an integer endpoint x multiplied by √(p/q), the checker computes the floor of √(x²p/q) by integer division and integer square root. The ceiling equals that floor only at exact equality. For negative x both endpoints are negated and exchanged. These operations round outward even for a non-square energy ratio.

## Read the outcome

- `same` establishes the same solution up to the stated rescaling and common Euler chart, assuming valid input proofs. Each directional test gives the rational scale, maximum deviation upper bound, target radius and lower bound for the remaining margin. Divide fields ending in `_num` by the report denominator except for `length_scale_num`, which uses `length_scale_den`. A positive margin gives strict containment.
- `distinct` requires disjoint scale-invariant least-period intervals or brake shapes separated under both possible assignments of the phases. See [comparison rules](export.md).
- `unresolved` leaves the relation open. This includes overlapping boxes without strict containment, boundary contact, or different node counts when the separation tests fail. The program does not search for relabellings, phase shifts, alternate node sections or reversal maps.

The three outcomes have exit status zero. An input mismatch, failed replay or contradiction between containment and the recorded observables returns a nonzero status. No outcome establishes stability, completeness or global novelty.

---

[AI assistance](references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
