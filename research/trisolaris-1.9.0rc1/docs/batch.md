# Verifying a batch of candidates

Use the [interval verifier](inclusion.md) on a fixed candidate file, with a checkpoint after each row. The input can be the `candidates.jsonl` file of a completed [search](discovery.md), any JSON Lines file in the same shooting format, or one object in a `.json` file. Finish writing the input and [build the native kernels](../verification/README.md#3-integrate-the-same-row-from-scratch) before starting.

## First pass and continuation

From the source checkout, replace `trial/candidates.jsonl` with your input. Leave the run directory absent for the first command.

```sh
python verification/batch.py trial/candidates.jsonl --limit 1 --workers 4 -o proofs
python verification/batch.py trial/candidates.jsonl --limit 5 --workers 4 -o proofs --resume
```

`--limit` counts **all rows from the starting position**, including previously completed, invalid and inconclusive rows. The second command processes at most four additional rows. If fewer rows exist, the batch stops at the end of the file. The limit bounds row count. The time required for an individual inclusion varies with the trajectory.

- `--start N` selects the first physical line, counting from 1. Blank lines count and produce invalid results. Use a separate output directory for each starting position.
- `--workers N` sets the number of concurrent flights within one row, from 1 to 32. The default is 2. Rows run sequentially.
- `--method direct`, `segments`, `extended` and [`narrow`](inclusion.md#narrower-boxes) use the corresponding single-candidate kernels. The default `auto` tries direct first and retries with extended after a centre capacity error, a direct interval flight failure or a failed contraction or inclusion. Validation errors and label mismatches do not trigger a retry. The row stores the errors for each failed method.

The summary on standard output counts `included`, `invalid` and `inconclusive` results. Exit code 0 means that all processed rows yielded inclusions. Code 1 means the pass completed with at least one invalid or inconclusive row in the cumulative window. Code 2 signals an operational or usage error. A failed calculation leaves the mathematical question open.

## Integrity and recovery

The batch directory holds an exact input snapshot and a manifest with SHA-256 digests of the input, verifier sources and selected native binaries. It also records the starting row, method sequence, worker count and Python, NumPy and SciPy versions. Identical input lines after stripping surrounding whitespace are ambiguous for export. Every selected occurrence of such a line is marked invalid, even if its duplicate lies outside the current window.

Each numbered file in `rows/` records the original row number, full line hash, stripped input hash and result. An included row also has an integer witness in `NNNNNNNN.cert.json`. Keep the directory together. The derived `summary.json` covers the completed prefix and may lag behind the row files during a pass.

After an interruption, repeat the command with `--resume` and a limit at least as large as the completed row count. The verifier checks the manifest, source snapshot, checkpoint sequence, checksums and exported witness bytes. It reuses finished results, including failures. It can finish exporting the last checkpoint after an interrupted write. A row interrupted during integration starts again. Use a new directory for changed inputs, software, settings or another attempt at an inconclusive result.

Checksums detect accidental changes. They cannot establish the validity of a mathematical proof. An inclusion concerns a nearby root in a specified chart. The number of successful rows alone does not establish how many inequivalent orbits were found.

## Export

After checking that at least one inclusion succeeded, [export the witnesses](export.md) from a completed pass. This example also re-integrates every included row and compares the results with the archived catalogue.

```sh
python verification/export.py trial/candidates.jsonl proofs/*.cert.json \
  --integrate --workers 4 --compare -o tables
```

For a faster inspection omit `--integrate`. That mode assumes the stored enclosures. Invalid and inconclusive rows remain available in the batch directory for review.

---

[AI assistance](references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
