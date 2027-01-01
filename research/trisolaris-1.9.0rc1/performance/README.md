# Timing the interval shooting kernel

The default [chain verifier](../verification/arb_chain/README.md) now uses C++ with deferred carries. The original loop and a Rust version of the same optimization are selectable for comparison. Rust is optional. Numerical search from triangles, the all-Arb integrator and the mass-box verifier use other kernels.

## What changed

In an [instrumented run](m4/phases.json) of four proof legs the position expansion accounted for 34.8% of time inside the step routine and the variational expansion for 55.7%. Both use fixed-point polynomial convolutions. We tested the same limb decomposition in [C++](../verification/arb_chain/acceleration/convolution.hpp) and [Rust](../verification/arb_chain/acceleration/dot.rs), leaving the integration method, precision, mesh policy and acceptance tests fixed.

With L little-endian 64-bit limbs the centre has 64L−27 fractional bits. In the product of limbs i,j the shift is 64(i+j−L)+27. Terms below diagonal L−2 are discarded as before. Each product on the next two diagonals is shifted right individually by 101 or 37 bits. Only the top limb is signed. Split each higher product into an unsigned low half and a high half with the product's signedness. Accumulate halves by diagonal. Apply carries once per convolution in arithmetic modulo 2^(64L).

The maximum order is 110 and L is at most six. The first bin is bounded in absolute value by 660·(2⁹¹+2²⁷). Each other bin takes at most 1320 halves, each smaller in magnitude than 2⁶⁴. Both the sums and the 27-bit shift during carry propagation fit the signed 128-bit intermediates. Radius and magnitude updates retain their original sequence, including the truncation allowance and overflow tests. See the [error bounds](../verification/arb_chain/bounds.md).

## Measurements

Apple M4, arm64, macOS 15.8.3, Apple Clang 17.0.0, rustc 1.97.1 (LLVM 22.1.6), FLINT 3.6.0 and Python 3.12.16. The machine also ran other work. The recorded one-minute load averages range from 9.28 to 13.09. CPU time includes child processes. Results describe these builds and inputs. They do not isolate a language effect.

| Workload | Original C++ | Deferred C++ | Rust kernel |
|---|---:|---:|---:|
| Proof legs | 18.485 / 16.377 | 14.438 / 12.610 | 15.687 / 13.636 |
| Shooting legs | 1.772 / 1.552 | 1.451 / 1.296 | 1.453 / 1.277 |
| Linearization legs | 1.769 / 1.578 | 1.766 / 1.538 | 1.972 / 1.756 |
| All legs | 22.026 / 19.508 | 17.656 / 15.444 | 19.113 / 16.669 |
| Full replay of S0068_7_3_1 | 16.762 / 28.771 | 15.554 / 25.467 | 15.900 / 27.604 |

Each cell gives elapsed / CPU seconds. The first four rows sum per-input medians across all six execution orders. Each of four archived centres contributes one leg in each of three modes. All 216 native calls matched the corresponding response byte for byte. The last row is a separate experiment with two workers, one forward and one reversed pass over the builds. The means include contraction and linear instability. All six replays matched the complete archived witness. Two passes give limited timing precision.

The C++ optimization gave 1.28× elapsed speed on proof legs and 1.08× on the one full replay. Rust gave 1.18× and 1.05× respectively. The linearization timings give little reason to change that part in isolation. No search throughput, full-catalogue speed or performance on another machine follows from these timings.

## Reproduce

The [settings](m4/settings.json), [leg measurements](m4/calls.jsonl), [full replays](m4/replay.jsonl) and [summary](m4/summary.json) are supplied. Use the [chain dependencies](../verification/arb_chain/README.md#requirements-and-build). Only the optional third build needs rustc. The Rust object has no external crates. Its internal bridge requires the checked alignment and offsets of the little-endian C++ integer layout. Use the differential tests on every new toolchain.

```sh
python performance/inspect_run.py performance/m4
bash verification/arb_chain/build.sh --check
bash verification/arb_chain/build.sh --check --backend original
bash verification/arb_chain/build.sh --check --backend rust
b=verification/arb_chain/build
python performance/compare.py "$b/original/leg" "$b/leg" "$b/rust/leg" -o timings
python performance/replay.py "$b/original/leg" "$b/leg" "$b/rust/leg" -o timings/replay.jsonl
python performance/inspect_run.py timings
```

The timing builds preceded final packaging. Rebuilt binaries matched all 36 distinct input and backend combinations by response digest. Executable hashes may differ across builds. The audit reconstructs requests, checks the recorded order and responses, and recomputes timings from the observations. Only a fresh run checks the dynamics.

The [differential test](../verification/arb_chain/differential.cpp) compares 79,200 weighted and unweighted convolutions against the original product loop, including signed values, nonzero accumulators and every degree used. It also checks 128,000 products in accumulated intervals against exact endpoint sums and compares 16 integrated segments with Arb. These controls test implementation consistency. They do not constitute a formal verification of either compiler.

Plato machine (by Konstantin Maltsev) · [AI assistance](../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
