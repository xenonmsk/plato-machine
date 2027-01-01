// Balanced radix 2^53 or 2^55, rescaled by degree so an entire convolution
// has a common shift. Only use the high product when the omitted terms
// cannot change the final floor. See docs/fast-confirmation.md.
using I = __int128;
using L = long long;
constexpr int K = P == 256 ? 55 : 53;
constexpr int limbs = P == 256 ? 6 : 3;
constexpr X off = X(1) << (K - 1);
constexpr X bias = []() {
  X a = 0;
  for (int i = 0; i < limbs; i++)
    a += off << (K * i);
  return a;
}();
static_assert((B == 384 && P == 256 && N == 88) ||
              (B == 192 && P == 128 && N == 44));
// At most 176 weighted products, each with at most six digit pairs.
// Preweighted signed digits and signed 128-bit bins retain their sign bit.
static_assert((I(1) << (K - 1)) * 263 < (I(1) << 63));
static_assert(176 * 263 * limbs < (I(1) << (127 - 2 * (K - 1))));
constexpr X mask = (off << 1) - 1;
template <int D> struct SplitCoefficient {
  L a[D][limbs], small[D][5];
  inline bool load(const V<D> &v, int k) {
    for (int j = 0; j < D; j++) {
      constexpr int maxwidth = P == 256 ? 288 : 157;
      if (absx(v.x[j]) >= (X(1) << (maxwidth - 3 * k)))
        return false;
      X z = (v.x[j] * (X(1) << (3 * k))) + bias;
      if constexpr (P == 256) {
        X zz = ((z - bias) >> 15) + bias;
#pragma clang loop unroll(full)
        for (int i = 0; i < 5; i++)
          small[j][i] = L((zz >> (i * K)) & mask) - L(off);
      }
#pragma clang loop unroll(full)
      for (int i = 0; i < limbs; i++)
        a[j][i] = L((z >> (i * K)) & mask) - L(off);
    }
    return true;
  }
};
template <int D, int C, int digits = limbs> struct HighProduct {
  static_assert(C >= 0 && C < 2 * digits - 1);
  static_assert(digits == limbs || (P == 256 && digits == 5 && C >= 4));
  I w[D][2 * digits - 1 - C]{};
  static inline __attribute__((always_inline)) void acc(I *p, const L *a,
                                                        const L *b, L m) {
#pragma clang loop unroll(full)
    for (int i = 0; i < digits; i++) {
      const L x = a[i] * m;
#pragma clang loop unroll(full)
      for (int j = 0; j < digits; j++) {
        if (i + j >= C)
          p[i + j - C] += I(x) * b[j];
      }
    }
  }
  inline __attribute__((always_inline)) void
  add(const SplitCoefficient<D> &a, const SplitCoefficient<D> &b, L m = 1) {
    auto a0 = [&]() {
      if constexpr (digits == 5)
        return a.small;
      else
        return a.a;
    }();
    auto b0 = [&]() {
      if constexpr (digits == 5)
        return b.small;
      else
        return b.a;
    }();
    acc(w[0], a0[0], b0[0], m);
#pragma clang loop unroll(full)
    for (int j = 1; j < D; j++) {
      acc(w[j], a0[j], b0[0], m);
      acc(w[j], a0[0], b0[j], m);
    }
  }
  // Each bin sums < 2^19 signed products of size at most 2^108.
  // The guard covers omitted diagonals and the optional low-bit drop.
  bool value(V<D> &v, int k) const {
    const int shift = P + 3 * k - K * C - (digits == 5 ? 30 : 0);
    if (shift < 88 || shift > 142)
      return false;
    constexpr I guard = I(1) << (K + 20);
    for (int j = 0; j < D; j++) {
      W t = 0;
#pragma clang loop unroll(full)
      for (int i = 0; i < 2 * digits - 1 - C; i++)
        t += W(w[j][i]) * (W(1) << (K * i));
      W top = t >> shift;
      auto rem = t - (top * (W(1) << shift));
      if (rem < guard || rem >= (W(1) << shift) - guard)
        return false;
      v.x[j] = narrow(top);
    }
    return true;
  }
};
