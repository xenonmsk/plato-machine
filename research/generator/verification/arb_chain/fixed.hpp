// Scaled signed fixed-point centres. The stored radius is nonnegative.
// The absolute-sum bound is checked before interpreting a modular accumulator.
#pragma once
#include <cfenv>
#include <climits>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <type_traits>
#ifdef __FAST_MATH__
#error "Fast math is unsafe for interval enclosures"
#endif
namespace fast {
using namespace std;
using I128 = __int128;
using U128 = unsigned __int128;
constexpr double cushion = 1.0000000001;
inline double up(double x) {
  test(x >= 0 && x < 1.e180, "range of positive bound");
  return x * cushion + 1.e-260;
}
static_assert(CHAR_BIT == 8 && sizeof(unsigned long) == 8 &&
              numeric_limits<double>::is_iec559);
template <int L> struct F {
  static_assert(L >= 2 && L <= 6);
  static constexpr int W = 64 * L, P = W - 27;
  using X = _BitInt(W);
  using U = unsigned _BitInt(W);
  static constexpr X unit = X(1) << P;
  X x;
  double r, m;
  static double eps() { return ldexp(1., -P); }
  static double size(X v) {
    U u = v < 0 ? U(0) - U(v) : U(v);
    double a = 0;
#pragma clang loop unroll(full)
    for (int i = 0; i < L; i++)
      a += double(uint64_t(u >> (i * 64))) * ldexp(1., 64 * i - P);
    return up(a);
  }
  static F zero() { return F{0, 0., 0.}; }
  static F integer(int n) { return F{X(n) * unit, 0., double(abs(n))}; }
  static F from(const B &b) {
    test(arb_is_finite(b.a) && b.upperabs() < B(128),
         "coefficient out of range");
    fmpz_t k;
    fmpz_init(k);
    arf_t z;
    arf_init(z);
    arf_mul_2exp_si(z, arb_midref(b.a), P);
    arf_get_fmpz(k, z, ARF_RND_DOWN);
    bool neg = fmpz_sgn(k) < 0;
    mp_limb_t words[L]{};
    fmpz_abs(k, k);
    fmpz_get_ui_array(words, L, k);
    U t = 0;
    for (int i = L - 1; i >= 0; i--)
      t = (t << 64) + words[i];
    X value = neg ? -X(t) : X(t);
    fmpz_clear(k);
    arf_clear(z);
    auto rad = b.rad();
    double e = arf_get_d(arb_midref(rad.a), ARF_RND_CEIL);
    return F{value, up(e + eps()), size(value)};
  }
  B out() const {
    test(m < 0x1p23 && r >= 0 && r < 1.e40, "invalid endpoint");
    U val = x < 0 ? U(0) - U(x) : U(x);
    mp_limb_t words[L];
    for (int j = 0; j < L; j++) {
      words[j] = uint64_t(val);
      val >>= 64;
    }
    fmpz_t k;
    fmpz_init(k);
    fmpz_set_ui_array(k, words, L);
    B b;
    arb_set_fmpz(b.a, k);
    fmpz_clear(k);
    if (x < 0)
      arb_neg(b.a, b.a);
    arb_mul_2exp_si(b.a, b.a, -P);
    return b.extra(B::dbl(r));
  }
  static inline U product(X a, X b) {
    U c = 0;
#pragma clang loop unroll(full)
    for (int i = 0; i < L; i++) {
#pragma clang loop unroll(full)
      for (int j = 0; j < L; j++) {
        if (i + j < L - 2)
          continue;
        // Only the most significant limb carries a sign.
        auto u = uint64_t(U(a) >> (64 * i)), v = uint64_t(U(b) >> (64 * j));
        int shift = 64 * (i + j) - P;
        if (i == L - 1 || j == L - 1) {
          I128 z = (i == L - 1 ? I128(int64_t(u)) : I128(u)) *
                   (j == L - 1 ? I128(int64_t(v)) : I128(v));
          c += shift >= 0 ? (U(z) << shift) : U(z >> (-shift));
        } else {
          U128 z = U128(u) * v;
          c += shift >= 0 ? (U(z) << shift) : U(z >> (-shift));
        }
      }
    }
    return c;
  }
  inline void addmul(const F &a, const F &b) {
    x = X(U(x) + product(a.x, b.x));
    r += a.m * b.r + b.m * a.r + a.r * b.r + (L * L) * eps();
    m += a.m * b.m + (L * L) * eps();
  }
  inline void close() {
    test(m < 0x1p23, "fixed accumulator");
    r = up(r);
    m = size(x);
  }
  double absup() const { return up(m + r); }
  F operator+(const F &a) const {
    X z = x + a.x;
    test(size(z) < 0x1p23, "fixed sum");
    return F{z, up(a.r + r), size(z)};
  }
  F operator-() const { return {-x, r, m}; }
  F operator-(const F &a) const { return *this + (-a); }
  F operator*(int n) const {
    test(abs(n) <= 1024 && m * abs(n) < 0x1p23, "fixed integer factor");
    return {x * n, up(r * abs(n)), up(m * abs(n))};
  }
  F operator/(int n) const {
    test(n > 0 && n < 320, "fixed divisor");
    const static auto small = []() {
      array<F, 320> t{};
      for (int i = 1; i < 320; i++)
        t[i] = {unit / i, eps(), size(unit / i)};
      return t;
    }();
    return *this * small[n];
  }
  F operator*(const F &a) const {
    F u = zero();
    u.addmul(*this, a);
    u.close();
    return u;
  }
};
constexpr int M = 118;
template <int L> using Poly = array<F<L>, M>;
#include "acceleration/convolution.hpp"
template <int L> F<L> dot(const Poly<L> &a, const Poly<L> &b, int k) {
  auto r = F<L>::zero();
#ifdef TRISOLARIS_ORIGINAL
  for (int i = 0; i <= k; i++)
    r.addmul(a[i], b[k - i]);
#else
  accumulate_poly<L>(r, a, b, k);
#endif
  r.close();
  return r;
}
struct Norm {
  double head[M], sum[M + 1];
  template <class Fn> void init(int n, Fn at) {
    sum[n] = 0;
    for (int j = n - 1; j >= 0; j--) {
      head[j] = at(j);
      sum[j] = up(head[j] + sum[j + 1]);
    }
  }
  double high(int n, const Norm &b) const {
    double z = 0;
    for (int j = 1; j < n; j++)
      z += head[j] * b.sum[n - j];
    return up(z);
  }
};
} // namespace fast
