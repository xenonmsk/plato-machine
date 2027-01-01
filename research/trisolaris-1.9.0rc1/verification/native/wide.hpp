// Fast outward dyadic arithmetic. X is signed, all products formed at twice
// its width. Reject before narrowing if the exact result would not fit.
#if defined(NARROW)
#ifndef EXTENDED
#error "Narrow mode requires extended endpoint tests"
#endif
constexpr int P = 285;
constexpr int BITS = 384;
#elif defined(EXTENDED)
constexpr int P = 229;
constexpr int BITS = 320;
#else
constexpr int P = 197;
constexpr int BITS = 256;
#endif
using X = _BitInt(BITS);
using W = _BitInt(2 * BITS);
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
struct B {
  X x, r;
  B(long a = 0) : x(checked(W(a) * one)), r(0) {}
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
    return *this * B(u, 1);
  }
  inline void mac(const B &a, const B &b) {
    x = checked(W(x) + ((W(a.x) * b.x) >> P));
    r = checked(W(r) + 2 + ((W(a.r) * b.mag() + W(ax(a.x)) * b.r) >> P));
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
    return {smallZ(a), smallZ((abs(a) + 1) * big(r) / big(low()) + 2)};
  }
  B root() const {
    require(x > r);
    Z lo = sqrt(Z(big(x - r) * scale)), hi = sqrt(Z(big(x + r) * scale));
    return {smallZ(lo), smallZ(hi - lo + 1)};
  }
  B operator/(const B &b) const { return *this * b.inv(); }
};
ostream &operator<<(ostream &o, const B &b) {
  return o << big(b.x) << " " << big(b.r) << " ";
}
