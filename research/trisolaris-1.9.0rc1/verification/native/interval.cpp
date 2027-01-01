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

#include "dyadic.hpp"
#include "state.hpp"
// Internal Taylor coefficients only. The step interface is still an integer ball.
#include <cstring>
namespace scaled {
using U = unsigned _BitInt(BITS);
using I = __int128;
constexpr double tiny = BITS == 128 ? 0x1p-101 : 0x1p-165;
constexpr double grow = 1. + 0x1p-40;
static_assert(P == BITS - 27);
// Signed top limb, unsigned lower limbs. Addition and left shift in U are modular.
// A finite absolute-sum bound in finish proves representability before use.
inline U product(X x, X y) {
  uint64_t a = x, b = y;
  if constexpr (BITS == 128) {
    int64_t c = x >> 64, d = y >> 64;
    return (U(I(c) * d) << 27) + U((I(a) * d) >> 37) + U((I(b) * c) >> 37) +
           U((H(a) * b) >> 101);
  } else {
    uint64_t c = x >> 64, d = y >> 64;
    int64_t e = (x >> 64) >> 64, f = (y >> 64) >> 64;
    return (U(I(e) * f) << 91) + (U(I(e) * d) << 27) + (U(I(f) * c) << 27) +
           U((I(e) * b) >> 37) + U((I(f) * a) >> 37) + U((H(c) * d) >> 37) +
           U((H(a) * d) >> 101) + U((H(b) * c) >> 101);
  }
}
inline double realmag(X v) {
  U a = U(ax(v));
  double d = double(uint64_t(a)) + 0x1p64 * double(uint64_t(a >> 64));
  if constexpr (BITS == 192)
    d += 0x1p128 * double(uint64_t((a >> 64) >> 64));
  return d * (tiny * grow);
}
inline X gridceil(double r) {
  if (r == 0)
    return 0;
  require(r > 0 && r < 0x1p22);
  uint64_t bits;
  memcpy(&bits, &r, sizeof bits);
  int exponent = int(bits >> 52) - 1023 - 52 + P;
  U mantissa = (bits & ((1ULL << 52) - 1)) | (1ULL << 52);
  if (exponent >= 0)
    return X(mantissa << exponent);
  if (exponent <= -53)
    return 1;
  return X(mantissa >> (-exponent)) + 1;
}
struct Ball {
  X x;
  double r, m;
  Ball() : x(0), r(0), m(0) {}
  Ball(const B &v) : x(v.x), r(realmag(v.r)), m(realmag(v.x)) {}
  Ball(X a, double rad) : x(checksmall(a)), r(rad), m(realmag(a)) {}
  B exact() const { return B(x, gridceil(r)); }
  Ball operator+(const Ball &v) const { return {x + v.x, (r + v.r) * grow}; }
  Ball operator-() const { return {-x, r}; }
  Ball operator*(long n) const {
    Ball v;
    v.r = r * abs(n) * grow;
    v.m = m * abs(n) * grow;
    if (!(v.m < 0x1p23))
      throw runtime_error("scale");
    v.x = X(U(x) * U(n));
    return v;
  }
  Ball operator/(long n) const {
    require(n > 0 && n <= 256);
    static Ball rec[257];
    auto &b = rec[n];
    if (b.x == 0)
      b = Ball(smallZ(scale / n), tiny);
    return *this * b;
  }
  void mac(const Ball &a, const Ball &b) {
    x = X(U(x) + product(a.x, b.x));
    m += a.m * b.m;
    if (proof)
      r += (a.m + a.r) * b.r + a.r * b.m + err * tiny;
  }
  void finish() {
    // At most 480 products. 2^22 + 480*9*tiny < 2^24.
    if (!(m < 0x1p22 && r < 0x1p22))
      throw runtime_error("series capacity");
    m = realmag(x);
    if (proof)
      r *= grow;
  }
  Ball operator*(const Ball &b) const {
    Ball c;
    c.mac(*this, b);
    c.finish();
    return c;
  }
  Ball root() const { return Ball(exact().root()); }
  Ball inv() const { return Ball(exact().inv()); }
  Ball operator/(const Ball &b) const { return *this * b.inv(); }
};
template <int M> struct D {
  Ball x;
  array<Ball, M> g;
  D(Ball a = Ball()) : x(move(a)) {}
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
double width[8];
#include "tail.hpp"
// Scaled Taylor coefficients in t/h. Sum through N+1 in position and N in velocity.
template <int M> State<M> series(const State<M> &s, Ball h, int N) {
  using T = D<M>;
  T H(h);
  static array<T, 4> q[130];
  require(N > 0 && N <= 120);
  static array<T, 2> d[3][128];
  static T a[3][128], b[3][128];
  T ai[3];

  for (int i = 0; i < 4; i++) {
    q[0][i] = s[i];
    q[1][i] = s[i + 4] * H;
  }
  State<M> y = s;
  for (double &r : width)
    r = 0;
  for (int k = 0; k < N; k++) {
    T f[3][2];
    for (int l = 0; l < 3; l++) {
      auto &x = d[l];
      auto &r = a[l];
      auto &w = b[l];
      for (int i = 0; i < 2; i++)
        x[k][i] = diff(q[k].data(), l, i);
      T z;
      for (int j = 0; 2 * j < k; j++) {
        z.mac(x[j][0], x[k - j][0]);
        z.mac(x[j][1], x[k - j][1]);
      }
      z.finish();
      z = z * 2;
      if (!(k % 2)) {
        z.mac(x[k / 2][0], x[k / 2][0]);
        z.mac(x[k / 2][1], x[k / 2][1]);
      }
      z.finish();
      r[k] = z;
      if (!k) {
        ai[l] = z.inv();
        w[0] = ai[l] * z.root().inv();
      } else {
        T u;
        for (int j = 1; j <= k; j++)
          u.mac(r[j] * (-2 * k - j), w[k - j]);
        u.finish();
        w[k] = u * ai[l] / (2 * k);
      }
      for (int j = 0; j <= k; j++)
        for (int i = 0; i < 2; i++)
          f[l][i].mac(w[j], x[k - j][i]);
      for (auto &v : f[l])
        v.finish();
    }
    for (int i = 0; i < 4; i++) {
      T force = i < 2 ? f[2][i] - f[1][i] : -f[2][i - 2] - f[0][i - 2];
      T v;
      v.x = force.x * h / (k + 1);
      for (int j = 0; j < M; j++)
        v.g[j] = force.g[j] * h / (k + 1);
      q[k + 2][i].x = v.x * h / (k + 2);
      for (int j = 0; j < M; j++)
        q[k + 2][i].g[j] = v.g[j] * h / (k + 2);
      width[i] += q[k + 1][i].x.m + q[k + 1][i].x.r;
      width[i + 4] += v.x.m + v.x.r;
      y[i] = y[i] + q[k + 1][i];
      y[i + 4] = y[i + 4] + v;
    }
  }
  tail(y, h, N, q, d, a, b, ai);
  return y;
}

} // namespace scaled
template <int M> State<M> series(const State<M> &s, B h, int N) {
  scaled::State<M> z;
  for (int i = 0; i < 8; i++) {
    z[i].x = scaled::Ball(s[i].x);
    for (int j = 0; j < M; j++)
      z[i].g[j] = scaled::Ball(s[i].g[j]);
  }
  auto y = scaled::series(z, scaled::Ball(h), N);
  State<M> result;
  for (int i = 0; i < 8; i++) {
    result[i].x = y[i].x.exact();
    for (int j = 0; j < M; j++)
      result[i].g[j] = y[i].g[j].exact();
  }
  return result;
}
#include "crossings.hpp"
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
  string word = "0";
  int sign = 0;
  X dm = 100 * S;
  int steps = 0;
  bool tail = false;
  while (left.x > 0) {
    double dt = 10;
    for (int l = 0; l < 3; l++) {
      double d = hypot(diff(s.data(), l, 0).x.val(), diff(s.data(), l, 1).x.val());
      double vel = hypot(diff(s.data(), l, 4).x.val(), diff(s.data(), l, 5).x.val());
      dt = min(dt, min(sqrt(d * d * d / 2), d / vel));
    }
    double step48 = ldexp(dt * factor, 48);
    require(step48 >= 1 && step48 < 0x1p62);
    B h(W((long)step48) << (P - 48), 0);
    if (h.x >= left.x)
      h = left;
    require(h.x > h.r && ++steps < 10000);
    {
      auto next = series(s, h, n);
      State<0> z;
      for (int i = 0; i < 8; i++) {
        z[i].x = s[i].x;
        z[i].x.r =
            checked(W(z[i].x.r) + scaled::gridceil(scaled::width[i] * 1.00000001 + 1.e-150));
      }
      for (int l = 0; l < 3; l++) {
        auto x = diff(z.data(), l, 0), v = diff(z.data(), l, 1);
        auto bound = x * x + v * v;
        require(bound.x.x > bound.x.r);
        dm = min(dm, X(bound.x.x - bound.x.r));
      }
      if (M) {
        bool moving = false;
        for (int j = 4; j < 8; j++)
          if (z[j].x.low() > 0)
            moving = true;
        if (!moving || tail) {
          tail = true;
          auto f = rhs(z);
          D<0> slope;
          for (int j = 0; j < 4; j++)
            slope = slope + (z[j] * 2 + z[j ^ 2]) * f[j + 4] +
                    (z[j + 4] * 2 + z[(j ^ 2) + 4]) * z[j + 4];
          require(slope.x.x + slope.x.r < 0 && endpoint);
        }
      }
      if constexpr (M && BITS == 128) {
        int after = orientation(area2(next));
        require(after != 0);
        if (!orientation(area2(z))) {
          if (!orientation(area_speed(z)))
            throw runtime_error("area derivative");
          if (sign && after != sign)
            word += char('0' + middle(z));
        } else
          require(sign == after);
        sign = after;
      }
      s = next;
    }
    left.x -= h.x;
  }
  auto out = chart(s);
  State<1> y;
  auto f = rhs(s);
  for (int i = 0; i < 8; i++) {
    y[i].x = s[i].x;
    y[i].g[0] = f[i].x;
  }
  auto time = chart(y);
  cout << steps << " " << big(dm) << " ";
  for (auto &j : s)
    cout << j.x;
  for (int i = 0; i < 5; i++) {
    cout << out[i].x;
    for (auto &g : out[i].g)
      cout << g;
    cout << time[i].g[0];
  }
  if constexpr (M && BITS == 128) {
    for (int i = 0; i < 4; i++)
      for (auto &g : s[i].g)
        cout << g;
    cout << word.size() << " " << word;
  }
  cout << endl;
}
int run_all() {
  require(fegetround() == FE_TONEAREST);
  int m, n, side, end;
  double factor;
  Z radius, energy;
  while (cin >> m >> n >> factor >> radius >> energy >> side >> end) {
    require((m == 0 || m == 1) && n >= 2 && n <= 120 && factor > 0 && factor < 1 &&
            (side == 0 || side == 1) && (end == 0 || end == 1));
    B par[6];
    for (auto &p : par) {
      Z center;
      cin >> center;
      p.x = smallZ(center);
      p.r = smallZ(radius);
    }
    require(cin.good() && radius >= 0 && par[4].x > par[4].r && par[5].x > par[5].r);
    if (m)
      fly<4>(par, B(smallZ(energy), 0), side, n, factor, end);
    else
      fly<0>(par, B(smallZ(energy), 0), side, n, factor, end);
  }
  return 0;
}

int main() {
  try {
    return run_all();
  } catch (const exception &e) {
    cerr << e.what() << endl;
    return 2;
  }
}
