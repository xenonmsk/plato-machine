#include <cfenv>
#include <climits>
#include <limits>
#include <cstdint>
#include <gmpxx.h>
#include <array>
#include <iostream>
#include <cmath>
#include <algorithm>
#include <stdexcept>
using namespace std;
using Z = mpz_class;
constexpr int P = 56 * (DIGITS - 1);
const Z S = Z(1) << P;
void require(bool ok) {
  if (!ok)
    throw runtime_error("invalid bound");
}
// Closed intervals [x-r, x+r] on a fixed dyadic grid.
#if defined(__FAST_MATH__) || defined(FAST)
#error "Proof kernels require interval arithmetic and strict IEEE semantics"
#endif
static_assert(CHAR_BIT == 8 && sizeof(long) == 8 && GMP_NUMB_BITS == 64);
static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559 &&
              std::numeric_limits<double>::digits == 53);
constexpr bool proof = true;

struct B {
  Z x, r;
  B(long a = 0) : x(a * S), r(0) {}
  B(Z a, Z b) : x(move(a)), r(move(b)) {}
  Z mag() const { return abs(x) + r; }
  Z low() const { return abs(x) - r; }
  double val() const { return ldexp(x.get_d(), -P); }
  B operator-() const { return {-x, r}; }
  B operator+(const B &b) const { return {x + b.x, r + b.r}; }
  B operator-(const B &b) const { return {x - b.x, r + b.r}; }
  B operator*(long n) const { return {x * n, r * abs(n)}; }
  B operator/(long n) const {
    require(n > 0);
    return {x / n, proof ? Z(r / n + (n <= 2 ? 1 : 2)) : Z(0)};
  }
  // accumulate in double scale
  void mac(const B &a, const B &b) {
    mpz_addmul(x.get_mpz_t(), a.x.get_mpz_t(), b.x.get_mpz_t());
    if (proof) {
      r += a.r * (abs(b.x) + b.r);
      r += abs(a.x) * b.r;
    }
  }
  void finish() {
    x >>= P;
    if (proof) {
      r >>= P;
      r += 2;
    }
  }
  B operator*(const B &b) const {
    B c;
    c.mac(*this, b);
    c.finish();
    return c;
  }
  B inv() const {
    require(low() > 0);
    Z a = S * S / x;
    return {a, proof ? Z((abs(a) + 1) * r / low() + 2) : Z(0)};
  }
  B root() const {
    require(x > r);
    Z lo = sqrt(Z((x - r) * S)), hi = sqrt(Z((x + r) * S));
    return {lo, proof ? Z(hi - lo + 1) : Z(0)};
  }
  B operator/(const B &b) const { return *this * b.inv(); }
};
ostream &operator<<(ostream &o, const B &b) { return o << b.x << " " << b.r << " "; }
template <int M> struct D {
  B x;
  array<B, M> g;
  D(B a = B()) : x(move(a)) {}
  D operator+(const D &b) const {
    D c(x + b.x);
    for (int i = 0; i < M; i++)
      c.g[i] = g[i] + b.g[i];
    return c;
  }
  D operator-() const { return *this * (-1); }
  D operator-(const D &b) const { return *this + (-b); }
  D operator*(long n) const {
    D c(x * n);
    for (int i = 0; i < M; i++)
      c.g[i] = g[i] * n;
    return c;
  }
  D operator/(long n) const {
    D c(x / n);
    for (int i = 0; i < M; i++)
      c.g[i] = g[i] / n;
    return c;
  }
  void mac(const D &a, const D &b) {
    x.mac(a.x, b.x);
    for (int i = 0; i < M; i++) {
      g[i].mac(a.x, b.g[i]);
      g[i].mac(a.g[i], b.x);
    }
  }
  void finish() {
    x.finish();
    for (auto &b : g)
      b.finish();
  }
  D operator*(const D &b) const {
    D c;
    c.mac(*this, b);
    c.finish();
    return c;
  }
  D inv() const {
    D c(x.inv());
    for (int i = 0; i < M; i++)
      c.g[i] = -g[i] * c.x * c.x;
    return c;
  }
  D root() const {
    D c(x.root());
    for (int i = 0; i < M; i++)
      c.g[i] = g[i] / (c.x * 2);
    return c;
  }
  D operator/(const D &b) const { return *this * b.inv(); }
};
template <int M> using State = array<D<M>, 8>;
template <int M> D<M> diff(const D<M> *q, int l, int i) {
  return l == 2 ? q[i + 2] - q[i] : q[i + 2 * l] + q[i + 2 - 2 * l] * 2;
}
template <int M> State<M> rhs(const State<M> &s, Z *d2 = nullptr) {
  D<M> f[3][2];
  State<M> y;
  for (int l = 0; l < 3; l++) {
    auto x = diff(s.data(), l, 0), z = diff(s.data(), l, 1);
    auto a = x * x + z * z;
    if (d2)
      *d2 = min(*d2, Z(a.x.x - a.x.r));
    auto g = a.inv() * a.root().inv();
    f[l][0] = x * g;
    f[l][1] = z * g;
  }
  for (int i = 0; i < 4; i++)
    y[i] = s[i + 4];
  for (int i = 0; i < 2; i++) {
    y[i + 4] = f[2][i] - f[1][i];
    y[i + 6] = -f[2][i] - f[0][i];
  }
  return y;
}
template <int M> D<M> Iprime(const State<M> &s) {
  D<M> a;
  for (int i = 0; i < 4; i++)
    a = a + (s[i] * 2 + s[i ^ 2]) * s[i + 4];
  return a;
}
template <int M> array<D<M>, 5> chart(const State<M> &s) {
  auto x = s[2] - s[0], y = s[3] - s[1], u = s[6] - s[4], v = s[7] - s[5],
       r = (x * x + y * y).inv();
  auto a = (s[0] + s[2]) * (-3) / 2, b = (s[1] + s[3]) * (-3) / 2;
  auto p = (a * x + b * y) * r, q = (b * x - a * y) * r;
  a = (s[4] + s[6]) * (-3) / 2 - p * u + q * v;
  b = (s[5] + s[7]) * (-3) / 2 - p * v - q * u;
  return {p, q, (a * x + b * y) * r, (b * x - a * y) * r, Iprime(s)};
}
#include "digits.hpp"
template <int M> void fly(B *par, B energy, int side, int n, double factor, int endpoint) {
  using T = D<M>;
  T a(par[0]), b(par[1]), u(par[2]), v(par[3]);
  if constexpr (M) {
    a.g[0] = b.g[1] = u.g[2] = v.g[3] = B(1);
  }
  auto w = -(a * 2 + b) * v / (a + b * 2),
       U = (b - a).inv() + (-a * 2 - b).inv() + (a + b * 2).inv();
  auto x = (((U + T(energy)) * 4 - u * u * 3 - (v * v + w * w + v * w) * 4).root() - u) / 2;
  State<M> s = {a, T(), b, T(), u, v, x, w};
  if (side)
    s = {-b, T(), -a, T(), x, w, u, v};
  B left = par[4 + side];
  int steps = 0;
  while (left.x > 0) {
    double dt = 10;
    for (int l = 0; l < 3; l++) {
      double d = hypot(diff(s.data(), l, 0).x.val(), diff(s.data(), l, 1).x.val());
      double vel = hypot(diff(s.data(), l, 4).x.val(), diff(s.data(), l, 5).x.val());
      dt = min(dt, min(sqrt(d * d * d / 2), d / vel));
    }
    B h(Z(ldexp(dt * factor, 48)) << (P - 48), 0);
    if (h.x >= left.x)
      h = left;
    require(h.x > h.r && ++steps < 10000);
    calc::State w;
    for (int i = 0; i < 8; i++)
      w[i] = calc::Ball::from(s[i].x);
    auto y = calc::series(w, calc::Ball::from(h), n);
    for (int i = 0; i < 8; i++)
      s[i].x = y[i].to();
    left.x -= h.x;
  }
  auto out = chart(s);
  // Only the four chart fields and the dilatation enter the correction.
  State<1> y;
  auto f = rhs(s);
  for (int i = 0; i < 8; i++) {
    y[i].x = s[i].x;
    y[i].g[0] = f[i].x;
  }
  auto time = chart(y);
  for (int i = 0; i < 5; i++) {
    cout << out[i].x;
    cout << time[i].g[0];
  }
  cout << endl;
}
int process() {
  require(fegetround() == FE_TONEAREST);
  int m, n, side, end;
  double factor;
  Z radius, energy;
  while (cin >> m >> n >> factor >> radius >> energy >> side >> end) {
    require(m == 0 && n >= 2 && n <= 120 && factor > 0 && factor < 1 && radius == 0 &&
            (side == 0 || side == 1));
    B par[6];
    for (auto &p : par) {
      cin >> p.x;
      p.r = radius;
    }
    require(cin.good() && radius >= 0 && par[4].x > radius && par[5].x > radius);
    fly<0>(par, B(energy, 0), side, n, factor, end);
  }
  return 0;
}
int main() {
  try {
    return process();
  } catch (const exception &e) {
    cerr << e.what() << endl;
    return 2;
  }
}
