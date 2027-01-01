// Outward dyadic arithmetic with a signed centre and a nonnegative radius.
#ifndef BITS
#define BITS 128
#endif
using X = _BitInt(BITS);
using W = _BitInt(2 * BITS);
#ifdef FRAC
constexpr int P = FRAC;
#else
constexpr int P = BITS - 27;
#endif
const X one = X(1) << P;
const X lim = X(1) << (BITS - 3);
const X S = one;
inline X ax(X a) { return a >= 0 ? a : -a; }
inline X checked(W a) {
  if (a >= lim || a <= -W(lim))
    throw runtime_error("capacity");
  return X(a);
}
inline Z big(X a) {
  unsigned long m[(BITS + 63) / 64] = {};
  X v = ax(a);
  for (int j = 0; j < (BITS + 63) / 64; j++) {
    m[j] = (unsigned long)v;
    v >>= 64;
  }
  Z t;
  mpz_import(t.get_mpz_t(), (BITS + 63) / 64, -1, 8, 0, 0, m);
  if (a < 0)
    t = -t;
  return t;
}
inline X smallZ(const Z &b) {
  require(mpz_sizeinbase(b.get_mpz_t(), 2) <= BITS - 3);
  X a = 0;
  for (int i = (BITS - 1) / 64; i >= 0; i--)
    a = (a << 64) + mpz_getlimbn(b.get_mpz_t(), i);
  return b < 0 ? -a : a;
}
const Z scale = Z(1) << P;

// Inputs are nonnegative, <2^(BITS-2). The scaled product is bounded
// from below by summing individually floored limb products. Every pair
// loses <1 ulp, including entirely omitted terms.
using L = unsigned long long;
using H = unsigned __int128;
static_assert(BITS == 128 || BITS == 192);
static_assert(P == BITS - 27);
constexpr int err = (BITS / 64) * (BITS / 64);
inline X prod(X x, X y) {
  L a = x, b = y, c = x >> 64, d = y >> 64;
  if constexpr (BITS == 128) {
    H high = H(c) * d;
    if (high >= (H(1) << 98))
      throw runtime_error("wide product");
    X t = X(high << 27) + X((H(a) * d) >> 37) + X((H(b) * c) >> 37) + X((H(a) * b) >> 101);
    return t;
  } else {
    L e = X(x >> 64) >> 64, f = X(y >> 64) >> 64;
    H high = H(e) * f;
    if (high >= (H(1) << 98))
      throw runtime_error("wide product");
    return (X(high) << 91) + (X(H(e) * d) << 27) + (X(H(f) * c) << 27) + X((H(e) * b) >> 37) +
           X((H(f) * a) >> 37) + X((H(c) * d) >> 37) + X((H(a) * d) >> 101) +
           X((H(b) * c) >> 101);
  }
}
inline X checksmall(X t) {
  if (t <= -lim || t >= lim)
    throw runtime_error("capacity");
  return t;
}
struct B {
  X x, r;
  B(long a = 0) : x(checked(W(a) * one)), r(0) {}
  B(X a, X b) : x(checksmall(a)), r(checksmall(b)) { require(b >= 0); }
  B(W a, W b) : x(checked(a)), r(checked(b)) { require(b >= 0); }
  X mag() const { return ax(x) + r; }
  X low() const { return ax(x) - r; }
  double val() const { return ldexp(big(x).get_d(), -P); }
  B operator-() const { return {-x, r}; }
  B operator+(const B &b) const { return {x + b.x, r + b.r}; }
  B operator-(const B &b) const { return {x - b.x, r + b.r}; }
  B operator*(long n) const { return {W(x) * n, W(r) * abs(n)}; }
  B operator/(long n) const {
    require(n > 0 && n <= 256);
    static X reciprocals[257] = {};
    X &u = reciprocals[n];
    if (!u)
      u = smallZ(scale / n);
    return *this * B(u, X(proof ? 1 : 0));
  }
  inline void mac(const B &a, const B &b) {
    X m = prod(ax(a.x), ax(b.x));
    x = checksmall(x + (((a.x < 0) != (b.x < 0)) ? -m : m));
    if (proof)
      r = checksmall(r + 3 * err + prod(a.r, b.mag()) + prod(ax(a.x), b.r));
  }
  void finish() {}
  B operator*(const B &b) const {
    B c;
    c.mac(*this, b);
    return c;
  }
  B inv() const {
    require(low() > 0);
    Z a = scale * scale / big(x);
    return {smallZ(a), proof ? smallZ((abs(a) + 1) * big(r) / big(low()) + 2) : X(0)};
  }
  B root() const {
    require(x > r);
    Z lo = sqrt(Z(big(x - r) * scale)), hi = sqrt(Z(big(x + r) * scale));
    return {smallZ(lo), proof ? smallZ(hi - lo + 1) : X(0)};
  }
  B operator/(const B &b) const { return *this * b.inv(); }
};
ostream &operator<<(ostream &o, const B &b) { return o << big(b.x) << " " << big(b.r) << " "; }
