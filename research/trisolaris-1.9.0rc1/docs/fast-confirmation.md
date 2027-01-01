# High-precision confirmation and numerical equivalence

The timed searches in [the protocol](../benchmark/PROTOCOL.md) share one finalizer. Its answer includes the quarter-period stop, labelled return, positive sampled distances, crossing checks and the reason for any rejected trial. This is a numerical test of a candidate. The [interval solver](inclusion.md) has separate kernels and a separate claim.

## Work avoided

The main cost in the original implementation was multiplying Taylor coefficients as full signed integers. The 128-bit fractional grid uses a 192-bit word. The 256-bit grid uses a 384-bit word. A Taylor convolution at degree k requires sums of products of coefficient j and coefficient k−j. Each sum is rounded down once, after all terms have been added.

[The optimized kernel](../benchmark/high.hpp) tries to compute that same floor from the high product digits. When the discarded part might change the floor, [the original full-width sum](../benchmark/flow.cpp) is evaluated. Compaction can also fail on a large coefficient. That pair then uses full sums until the next integration step. This is internal arithmetic dispatch. It never licenses a solution past an acceptance test.

The line search also computes a state-only residual for shortened trials. A trial with a potential decrease is always recomputed with the full variational columns. The state map and integration mesh do not depend on the tangent columns. A rejected trial cannot update the Newton state. The high-precision quarter-period polish still evaluates the derivatives on the terminal pass. This preserves the capacity guard on those columns. The full-period return always takes place.

A step h stored as a fixed-point integer H can sometimes be written exactly as m × 2⁻⁸⁴. The implementation tests H = m × 2^(P−84) and 0 < m < 2¹⁰⁰ using integer arithmetic. If these tests hold, floor(XH / 2ᴾ) = floor(Xm / 2⁸⁴). The signed product with a B-bit coefficient fits B+128 bits. This path preserves the existing capacity test and subsequent small-divisor rounding. All other step sizes use the full product.

## Why a retained floor is exact

Set P to 128 or 256, d to 53 or 55 respectively and b = 2ᵈ. For an integer coefficient Xⱼ form Qⱼ = 2³ʲ Xⱼ. All products at total degree k then have the same extra factor 2³ᵏ. Three or six balanced digits represent Q exactly when |Q| is below 2¹⁵⁷ or 2²⁸⁸ respectively. A digit lies in [−2ᵈ⁻¹,2ᵈ⁻¹). The range gate is evaluated before multiplication by the power of two. The split adds an offset 2ᵈ⁻¹ at every digit position, extracts unsigned digits, and subtracts the offset from each extracted digit.

For 256 fractional bits and k ≥ 28, the compact product instead uses five digits representing ⌊Q / 2¹⁵⌋. The quotient has magnitude at most 2²⁷³. Let h be 15 in this case and 0 otherwise. Products with digit indices summing to less than C are omitted, where

```math
C=\left\lfloor\frac{P+3k-2h-88}{d}\right\rfloor,\qquad
s=P+3k-2h-dC.
```

Each retained bin is a signed 128-bit integer. In the largest kernel the derivative of a convolution has at most 176 weighted scalar products. The largest weight magnitude is 261. A bin has magnitude below 176 × 263 × 6 × 2¹⁰⁸ < 2¹²⁷, with signed preweighted digits fitting in 64 bits. The smaller kernel obeys the same bounds. The bin reconstruction fits in the original doubled width. The largest power of two in that reconstruction is at most 2²¹² for 128 fractional bits or 2³⁸⁵ for 256 fractional bits.

Let Z be the sum of retained bins in units of bᶜ. The error from discarded lower diagonals in these units is at most

```math
176\cdot263\cdot6\,2^{108-55}/(1-2^{-53}) < 2^{72}.
```

In the five-digit case C ≥ 4. Before truncation each operand divided by 2¹⁵ differs from its integer quotient by less than one. The additional error is bounded by 176 × 263 × (2²⁷⁴+1) / 2²²⁰ < 2⁷⁰. Thus a guard G = 2ᵈ⁺²⁰ covers both errors. The result is used only if the remainder of Z after floor division by 2ˢ lies in [G, 2ˢ−G). Every possible true value then has the same floor as the retained value. The implementation uses signed arithmetic shifts on Clang, including for negative sums. The constants and dispatch apply only to the two compiled combinations of precision and order. Recheck every bound if either changes.

## Reproduction and limitations

With the [build prerequisites](../verification/README.md#3-integrate-the-same-row-from-scratch) installed, run

```sh
bash benchmark/build.sh
bash benchmark/build.sh --check
bash benchmark/check_scale.sh
python benchmark/test_methods.py
```

The second command compares the fast rounding decision against an arbitrary-precision integer sum on all supported degrees with signed random values, zeros, boundary values, weighted products and derivative columns. It also tests out-of-range input. Whenever the rounding guard rejects an estimate, production uses full-width arithmetic. The third command tests the step-size multiplication, signed floors, reciprocal division and capacity limits against arbitrary-size integers for both supported grids.

To measure the complete finalizer, build the original benchmark from commit `0a39708` in a separate checkout. Use the same compiler, dependencies and flags. Supply paths to two trusted local builds.

```sh
python benchmark/confirmation_cost.py ../original/benchmark/build benchmark/build -o timing
```

This comparison uses [four saved numerical inputs](../benchmark/confirmation-inputs.json) from the original mixed-precision pilot. The first input tests a capacity failure. The other three have distinct local solutions. Two workers process the same queue in a separate process per run, with the old, new, new, old order. The summary requires identical outcomes, all returned fields and the sequence of digests of native integration responses. The timer covers the Python finalizer and native work. No lookup of an answer or previously computed flight is allowed. These four inputs are never passed to the timed search.

The two checks above do not prove the underlying integrator, exclude all compiler errors or establish a speed ratio on a different workload. The slower Cartesian audit and high-precision table refinement are outside both the confirmation microbenchmark and the paired search budget.

---

[AI assistance](references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
