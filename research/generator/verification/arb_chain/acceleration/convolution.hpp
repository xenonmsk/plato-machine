// The polynomial storage type is defined in fixed.hpp. No public C ABI for
// generic callers is intended. Rounding order is identical to F::addmul.
#ifdef TRISOLARIS_RUST
extern "C" bool trisolaris_dot(size_t, const void *, const void *, void *,
                               size_t, size_t);
#endif

// At most 110 terms of six limbs per convolution. The first bin takes
// at most 660 products of size < 2^91, plus the 27-bit low terms.
// Each higher bin takes at most 1320 signed or unsigned 64-bit pieces.
// Carries can thus be deferred in signed 128-bit lanes without overflow.
// Truncate *each* low product before adding it, as in F::product.
template <int L> struct Diagonals {
  I128 sums[L + 1]{};
  inline __attribute__((always_inline)) void add(typename F<L>::X a,
                                                 typename F<L>::X b) {
    using U = typename F<L>::U;
#pragma clang loop unroll(full)
    for (int i = 0; i < L; i++) {
#pragma clang loop unroll(full)
      for (int j = 0; j < L; j++) {
        const int d = i + j;
        if (d < L - 2)
          continue;
        auto u = uint64_t(U(a) >> (64 * i)), v = uint64_t(U(b) >> (64 * j));
        if (d == L - 2) {
          sums[0] += I128((U128(u) * v) >> 101);
          continue;
        }
        const bool is_signed = i == L - 1 || j == L - 1;
        U128 z = is_signed ? U128((i == L - 1 ? I128(int64_t(u)) : I128(u)) *
                                  (j == L - 1 ? I128(int64_t(v)) : I128(v)))
                           : U128(u) * v;
        if (d == L - 1) {
          sums[0] += is_signed ? (I128(z) >> 37) : I128(z >> 37);
        } else {
          sums[d - L + 1] += I128(uint64_t(z));
          sums[d - L + 2] += is_signed ? (I128(z) >> 64) : I128(z >> 64);
        }
      }
    }
  }
  auto finish() const {
    using U = typename F<L>::U;
    U value = U(sums[0]);
#pragma clang loop unroll(full)
    for (int i = 1; i <= L; i++)
      value += U(sums[i]) << (27 + 64 * (i - 1));
    return value;
  }
};

template <int L, int W = 0>
inline void accumulate_poly(F<L> &z, const Poly<L> &a, const Poly<L> &b,
                            int k) {
#ifdef TRISOLARIS_RUST
  static_assert(__BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__);
  constexpr size_t payload = (L + 1) / 2 * 16;
  static_assert(sizeof(F<L>) == payload + 16 && offsetof(F<L>, r) == payload &&
                offsetof(F<L>, m) == payload + 8);
  static_assert(alignof(F<L>) == 16);
  test(trisolaris_dot(L, a.data(), b.data(), &z, k, W),
       "Rust dot product rejected");
#elif defined(TRISOLARIS_DIAGONALS)
  Diagonals<L> roll;
  for (int j = (W ? 1 : 0); j <= k; j++) {
    auto x = a[j];
    if constexpr (W != 0)
      x = x * (2 * k + W * j);
    const auto &y = b[k - j];
    roll.add(x.x, y.x);
    z.r += x.m * y.r + y.m * x.r + x.r * y.r + (L * L) * F<L>::eps();
    z.m += x.m * y.m + (L * L) * F<L>::eps();
  }
  using T = F<L>;
  using U = typename T::U;
  z.x = static_cast<typename T::X>(U(z.x) + roll.finish());
#else
  for (int i = (W ? 1 : 0); i <= k; i++) {
    if constexpr (W == 0)
      z.addmul(a[i], b[k - i]);
    else
      z.addmul(a[i] * (2 * k + W * i), b[k - i]);
  }
#endif
}
