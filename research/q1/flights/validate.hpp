// Interval validator for the two signed Levi-Civita paths.
// Binary64 round-to-nearest, no reassociation, gradual underflow required.
#include <array>
#include <cfloat>
#include <utility>
#include <cmath>
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <cfenv>
#include <cstring>
#include <string>
#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__)
#error "unsafe floating-point mode"
#endif
#ifdef __clang__
#pragma STDC FENV_ACCESS ON
#pragma clang fp contract(off) reassociate(off)
#endif

using namespace std;
namespace {
inline void need(bool a, const char *what = "interval inclusion") {
  if (!a)
    throw runtime_error(what);
}
uint64_t bits(double x) {
  uint64_t b;
  memcpy(&b, &x, sizeof(b));
  return b;
}
// Round to nearest before expanding one representable step in either
// direction. The default mode takes a larger step if the result is zero.
inline double UP(double x) {
  need(isfinite(x), "nonfinite endpoint");
#ifdef FLIGHT_NEXTAFTER
  double y = nextafter(x, numeric_limits<double>::infinity());
#else
  if (x == 0)
    return 0x1p-990;
  uint64_t b = bits(x);
  if (x > 0)
    ++b;
  else
    --b;
  double y;
  memcpy(&y, &b, sizeof(y));
#endif
  need(isfinite(y), "endpoint overflow");
  return y;
}
inline double DN(double x) { return -UP(-x); }
void check_mode() {
  using F = numeric_limits<double>;
  static_assert(FLT_EVAL_METHOD == 0, "binary64 evaluation required");
  static_assert(F::is_iec559 && F::radix == 2 && F::digits == 53 && sizeof(double) == 8);
  static_assert(F::min_exponent == -1021 && F::max_exponent == 1024 && F::has_denorm == denorm_present);
  need(fegetround() == FE_TONEAREST, "round to nearest required");
  need(bits(1) == UINT64_C(0x3ff0000000000000) && bits(-1) == UINT64_C(0xbff0000000000000) &&
           bits(F::denorm_min()) == 1,
       "binary64 bit layout");
  volatile double d = F::denorm_min(), n = F::min(), h = .5;
  volatile double y = n * h;
  need(y > 0 && y < n && y + y == n && d + d > d && (d + d) * h == d, "gradual underflow");
  volatile double a = 1 + 0x1p-27, b = 1 - 0x1p-27, c = 1;
  need(a * b - c == 0, "unexpected multiply-add contraction");
  for (double x : {1., -1., n, -n, d, -d, 0x1.123456789abcp+70, -0x1.111p-400}) {
    need(UP(x) == nextafter(x, F::infinity()) && DN(x) == nextafter(x, -F::infinity()),
         "outward rounding");
  }
  need(UP(0) > 0 && DN(0) < 0, "zero rounding");
}
void check_exceptions() {
  need(fegetround() == FE_TONEAREST && !fetestexcept(FE_INVALID | FE_DIVBYZERO | FE_OVERFLOW),
       "arithmetic environment");
}
struct I {
  double l, r;
  I(double x = 0) : l(x), r(x) {}
  I(double x, double y) : l(x), r(y) {}
  double v() const { return .5 * (l + r); }
  double mag() const { return max(abs(l), abs(r)); }
  bool inside(I a) const { return l > a.l && r < a.r; }
  bool valid() const { return l <= r && isfinite(l) && isfinite(r); }
};
inline I operator+(I a, I b) { return {DN(a.l + b.l), UP(a.r + b.r)}; }
inline I operator-(I a, I b) { return {DN(a.l - b.r), UP(a.r - b.l)}; }
inline I operator-(I a) { return {-a.r, -a.l}; }
inline I operator*(I a, I b) {
  double x = a.l * b.l, y = a.l * b.r, z = a.r * b.l, w = a.r * b.r;
  need(isfinite(x) && isfinite(y) && isfinite(z) && isfinite(w), "interval product overflow");
  return {DN(min(min(x, y), min(z, w))), UP(max(max(x, y), max(z, w)))};
}
inline I recip(I a) {
  need(a.l > 0 || a.r < 0);
  return {DN(1 / a.r), UP(1 / a.l)};
}
inline I sqt(I a) {
  need(a.l > 0);
  return {DN(sqrt(a.l)), UP(sqrt(a.r))};
}
inline I uni(I a, I b) { return {min(a.l, b.l), max(a.r, b.r)}; }
// Enclose exact decimal thresholds by enclosing small integer ratios.
I rational(int64_t num, int64_t den) {
  constexpr int64_t limit = INT64_C(1) << 53;
  need(num > -limit && num < limit && den > 0 && den < limit, "rational threshold");
  return I(double(num)) * recip(I(double(den)));
}
// t[0] is the box value, t[1..8] its state variations and t[9]
// the value at the fixed centre. All ten slots are intervals.
constexpr int DIM = 10;
struct D {
  I t[DIM];
  D(double x = 0) { t[0] = t[9] = I(x); }
  double v() const { return t[9].v(); }
};
inline D operator+(const D &a, const D &b) {
  D c;
  for (int i = 0; i < 10; i++)
    c.t[i] = a.t[i] + b.t[i];
  return c;
}
inline D operator-(const D &a, const D &b) {
  D c;
  for (int i = 0; i < 10; i++)
    c.t[i] = a.t[i] - b.t[i];
  return c;
}
inline D operator-(const D &a) {
  D c;
  for (int i = 0; i < 10; i++)
    c.t[i] = -a.t[i];
  return c;
}
inline D operator*(const D &a, const D &b) {
  D c;
  for (int i = 1; i < 9; i++)
    c.t[i] = a.t[0] * b.t[i] + b.t[0] * a.t[i];
  c.t[0] = a.t[0] * b.t[0];
  c.t[9] = a.t[9] * b.t[9];
  return c;
}
inline D operator*(const D &a, double b) {
  D c;
  for (int i = 0; i < 10; i++)
    c.t[i] = a.t[i] * I(b);
  return c;
}
inline D operator*(double b, const D &a) { return a * b; }
D rcp(const D &a) {
  D c;
  c.t[0] = recip(a.t[0]);
  c.t[9] = recip(a.t[9]);
  I y = -c.t[0] * c.t[0];
  for (int i = 1; i < 9; i++)
    c.t[i] = a.t[i] * y;
  return c;
}
D operator/(D a, D b) { return a * rcp(b); }
D rt(D a) {
  D c;
  c.t[0] = sqt(a.t[0]);
  c.t[9] = sqt(a.t[9]);
  I y = I(.5) * recip(c.t[0]);
  for (int i = 1; i < 9; i++)
    c.t[i] = a.t[i] * y;
  return c;
}
struct C {
  D x, y;
};
C operator+(C a, C b) { return {a.x + b.x, a.y + b.y}; }
C operator-(C a, C b) { return {a.x - b.x, a.y - b.y}; }
C operator-(C a) { return {-a.x, -a.y}; }
C operator*(C a, D b) { return {a.x * b, a.y * b}; }
C operator*(C a, C b) { return {a.x * b.x - a.y * b.y, a.x * b.y + a.y * b.x}; }
C conj(C a) { return {a.x, -a.y}; }
D dot(C a, C b) { return a.x * b.x + a.y * b.y; }
D norm(C a) { return dot(a, a); }
// Select one analytic square-root formula at each occurrence. Its
// denominators and radicands must pass on the entire incoming box.
C root(C a) {
  D r = rt(norm(a));
  if (a.x.v() >= 0) {
    D u = rt((r + a.x) * .5);
    return {u, a.y / (2 * u)};
  }
  D v = rt((r - a.x) * .5);
  return {a.y / (2 * v), v};
}
struct X {
  C z, w, u, v;
  D t;
};
struct Cart {
  C q[3], p[3];
};
int ii(int i) { return (i + 1) % 3; }
int jj(int i) { return (i + 2) % 3; }
X encode(const Cart &a, int i, D t) {
  int j = ii(i), k = jj(i);
  C z = root(a.q[j] - a.q[k]);
  C w = (a.p[j] - a.p[k]) * conj(z) * .5;
  return {z, w, a.q[i] * 1.5, a.p[i] * 1.5, t};
}
Cart decode(const X &a, int i) {
  Cart c;
  int j = ii(i), k = jj(i);
  c.q[i] = a.u * (D(2) / 3);
  c.p[i] = a.v * (D(2) / 3);
  c.q[j] = (a.z * a.z - c.q[i]) * .5;
  c.q[k] = -c.q[i] - c.q[j];
  c.p[j] = a.z * a.w * rcp(norm(a.z)) - c.p[i] * .5;
  c.p[k] = -c.p[i] - c.p[j];
  return c;
}
X field(const X &a) {
  D b = norm(a.z);
  C r = a.z * a.z * .5, x = a.u - r, y = a.u + r;
  D p = rcp(rt(norm(x))), q = rcp(rt(norm(y))), h = (p + q - 1 - norm(a.v) / 3);
  C f = x * (p * p * p), g = y * (q * q * q);
  return {a.w, a.z * h + conj(a.z) * (f - g) * (.5 * b), a.v * b, (f + g) * (-1.5 * b), b};
}
X operator+(X a, X b) { return {a.z + b.z, a.w + b.w, a.u + b.u, a.v + b.v, a.t + b.t}; }
X operator*(X a, D b) { return {a.z * b, a.w * b, a.u * b, a.v * b, a.t * b}; }
D dil(const Cart &c) { return dot(c.q[0], c.p[0]) + dot(c.q[1], c.p[1]) + dot(c.q[2], c.p[2]); }
Cart launch(D x, D y, D p, D q) {
  D U = 1 + rcp(rt((x + .5) * (x + .5) + y * y)) + rcp(rt((x - .5) * (x - .5) + y * y));
  C u = {(x - .5) * p + y * q, (x - .5) * q - y * p}, v = {p, q};
  D K = norm(u) + norm(v) + dot(u, v);
  D h = (U + rt(U * U - 4 * K)) * .5;
  Cart c;
  c.q[2] = {x * h * (D(2) / 3), y * h * (D(2) / 3)};
  c.q[0] = (C{-h, 0} - c.q[2]) * .5;
  c.q[1] = -c.q[0] - c.q[2];
  c.p[2] = v * rcp(h);
  c.p[0] = u * rcp(h);
  c.p[1] = -c.p[0] - c.p[2];
  return c;
}
using Vec = array<D, 9>;
Vec unpack(const X &x) { return {x.z.x, x.z.y, x.w.x, x.w.y, x.u.x, x.u.y, x.v.x, x.v.y, x.t}; }
X pack(const Vec &v) { return {{v[0], v[1]}, {v[2], v[3]}, {v[4], v[5]}, {v[6], v[7]}, v[8]}; }
// An inflated trial box is only a proposal. Accept it only after
// strict Picard inclusion for every slot, including the clock.
X tube(X a, D h) {
  auto s = unpack(a), q = s;
  D range = h;
  range.t[0].l = 0;
  range.t[9].l = 0;
  for (int j = 0; j < 14; j++) {
    auto f = unpack(a + field(pack(q)) * range);
    bool done = true;
    for (int i = 0; i < 9; i++)
      for (int k = 0; k < 10; k++) {
        I e = uni(s[i].t[k], f[i].t[k]);
        need(e.valid());
        if (!e.inside(q[i].t[k])) {
          done = false;
          auto mid = e.v();
          double m = .66 * (e.r - e.l) + 1e-19;
          q[i].t[k] = uni(e, I(mid - m, mid + m));
        }
      }
    if (done) {
      for (const auto &slot : q)
        for (I v : slot.t)
          need(v.valid() && v.mag() < 1e10, "tube range");
      return pack(q);
    }
  }
  throw runtime_error("no tube");
}
constexpr int P = 23;
template <class T> using S = array<T, P + 1>;
template <class T, class U> auto mul(const S<T> &x, const S<U> &y, int i) {
#ifdef FLIGHT_NEXTAFTER
  auto sum = x[i] * y[0];
  for (int j = i - 1; j >= 0; j--)
    sum = sum + x[j] * y[i - j];
  return sum;
#else
  auto sum = x[0] * y[i];
  for (int j = 1; j <= i; j++)
    sum = sum + x[j] * y[i - j];
  return sum;
#endif
}
D atnorm(const S<C> &x, int n) {
  D a = dot(x[0], x[n]);
  for (int i = 1; i <= n; i++)
    a = a + dot(x[i], x[n - i]);
  return a;
}
// Taylor coefficients of y^(-1/2) and y^(-3/2).
void inverse(const S<D> &y, S<D> &p, S<D> &q, int k) {
  if (k == 0) {
    p[k] = rcp(rt(y[k]));
    q[k] = p[k] * p[k] * p[k];
    return;
  }
  D a, b;
  for (int i = 1; i <= k; i++) {
    a = a + y[i] * p[k - i] * double(2 * k - i);
    b = b + y[i] * q[k - i] * double(2 * k + i);
  }
  D r = rcp(y[0] * double(2 * k));
  p[k] = -r * a;
  q[k] = -r * b;
}
// Evaluate the polynomial through order p, or only its last
// coefficient for the normalized-time Taylor remainder on the tube.
X jet(X s, D h, int p, bool remainder) {
  S<C> z, w, u, v, x, y, f, g, bias, cw, acc, forcing;
  S<D> b, left, right, lp, lq, rp, rq, pot;
  z[0] = s.z;
  w[0] = s.w;
  u[0] = s.u;
  v[0] = s.v;
  S<X> terms;
  for (int i = 0; i < p; i++) {
    b[i] = atnorm(z, i);
    C dr = mul(z, z, i) * .5;
    x[i] = u[i] - dr;
    y[i] = u[i] + dr;
    left[i] = atnorm(x, i);
    right[i] = atnorm(y, i);
    inverse(left, lp, lq, i);
    inverse(right, rp, rq, i);
    f[i] = mul(x, lq, i);
    g[i] = mul(y, rq, i);
    bias[i] = f[i] - g[i];
    acc[i] = f[i] + g[i];
    cw[i] = conj(z[i]);
    C cz;
    for (int j = 0; j <= i; j++)
      cz = cz + cw[j] * bias[i - j];
    forcing[i] = cz;
    pot[i] = lp[i] + rp[i] - atnorm(v, i) / 3 - D(i == 0 ? 1 : 0);
    D scale = h / D(i + 1);
    z[i + 1] = w[i] * scale;
    w[i + 1] = (mul(z, pot, i) + mul(forcing, b, i) * .5) * scale;
    u[i + 1] = mul(v, b, i) * scale;
    v[i + 1] = mul(acc, b, i) * (-1.5) * scale;
    X q = {z[i + 1], w[i + 1], u[i + 1], v[i + 1], b[i] * scale};
    if (!remainder)
      terms[i] = q;
    else if (i + 1 == p)
      return q;
  }
  need(!remainder && p > 0);
  X total = terms[p - 1];
  for (int k = p - 2; k >= 0; --k)
    total = terms[k] + total;
  return s + total;
}
D ball(double x, double r, int j) {
  D a(x);
  a.t[0] = I(x) + I(-r, r);
  if (j >= 0)
    a.t[j + 1] = I(1);
  return a;
}
void put(const D &a, double *r) {
  for (int l = 0; l < 10; ++l) {
    need(a.t[l].valid());
    r[l * 2] = a.t[l].l;
    r[l * 2 + 1] = a.t[l].r;
  }
}
void binary_ok(const X &y, double &minb) {
  I b = norm(y.z).t[0], p = norm(y.u - y.z * y.z * .5).t[0], q = norm(y.u + y.z * y.z * .5).t[0];
  need(b.l > 0 && p.l > 0 && q.l > 0);
  minb = min(minb, min(b.l, min(sqt(p).l, sqt(q).l)));
}
// The first monitor groups consecutive substeps with undecided
// area sign, enforcing a common strictly monotone direction and label.
struct Track {
  int sign = 0, dir = 0, middle = 0, zone = 0;
  string labels;
  void step(const X &u, int i) {
    auto R = u.z * u.z;
    I area = (R.x * u.u.y - R.y * u.u.x).t[0];
    I b = norm(u.z).t[0];
    I w = norm(u.w).t[0], v = norm(u.v).t[0];
    need(b.l > 0 && area.valid() && w.valid() && v.valid());
    if (w.l <= 0 && v.l <= 0) {
      need((w * recip(b) + v * recip(I(3))).r < .5);
      if (zone == 1)
        zone = 2;
    } else {
      need(zone != 2);
      zone = 1;
    }
    int s = area.l > 0 ? 1 : area.r < 0 ? -1 : 0;
    if (s) {
      if (sign && sign != s) {
        need(dir == s && middle);
        labels += char('0' + middle);
      }
      sign = s;
      dir = middle = 0;
    } else {
      need(sign);
      C p = u.z * u.w * 2;
      I rate = (p.x * u.u.y - p.y * u.u.x).t[0] + b * (R.x * u.v.y - R.y * u.v.x).t[0];
      int h = rate.l > 0 ? 1 : rate.r < 0 ? -1 : 0;
      need(h && (!dir || dir == h));
      dir = h;
      I j = dot(R, u.u).t[0], q = b * b * I(.5);
      int m = norm(u.u).t[0].r < (q * I(.5)).l ? i + 1
              : j.l > q.r                      ? ii(i) + 1
              : j.r < -q.r                     ? jj(i) + 1
                                               : 0;
      need(m && (!middle || m == middle));
      middle = m;
    }
  }
};
// A second test checks both endpoints of every substep, uses
// projection thresholds for the middle body and decodes velocities
// on the whole tube, not just at the two mesh points.
struct Monitor {
  int count = 0, last = 0, ends = 0;
  double slow = 0, fast = 1;
  string labels;
  static I cross(C a, C b) { return (a.x * b.y - a.y * b.x).t[0]; }
  static int sign(I x) {
    need(x.valid());
    return (x.l > 0) - (x.r < 0);
  }
  static double lower(I x) {
    need(x.valid());
    return max(0., max(x.l, -x.r));
  }
  static int middle(const X &a, int i) {
    C r = a.z * a.z;
    I t = dot(r, a.u).t[0], h = norm(r).t[0] * I(.5);
    need(t.valid() && h.valid());
    if (t.r < -h.r)
      return jj(i);
    if (t.l > h.r)
      return ii(i);
    if (t.l > -h.l && t.r < h.l)
      return i;
    throw runtime_error("ambiguous middle body");
  }
  void speeds(const Cart &motion, bool edge) {
    double lo = 0, hi = 0;
    for (const auto &p : motion.p)
      for (I v : {p.x.t[0], p.y.t[0]}) {
        lo = max(lo, lower(v));
        hi = max(hi, v.mag());
      }
    if (edge) {
      need(hi < 0x1p-5, "slow tube");
      slow = max(slow, hi);
      ++ends;
    } else {
      need(lo > 0x1p-8, "interior speed");
      fast = min(fast, lo);
    }
  }
  void step(const X &pre, const X &post, const X &q, int i, int steps) {
    int s = sign(cross(pre.z * pre.z, pre.u)), t = sign(cross(post.z * post.z, post.u));
    need(s && t && (!last || s == last), "substep area endpoints");
    last = t;
    const C r = q.z * q.z;
    int u = sign(cross(r, q.u));
    int rate = sign(cross(q.z * q.w * 2, q.u) + cross(r, q.v * norm(q.z)));
    if (s == t) {
      need(u ? u == s : rate != 0, "unresolved tangency");
    } else {
      need(!u && rate == t, "nontransverse crossing");
      labels += char('1' + middle(q, i));
    }
    ++count;
    speeds(decode(q, i), count == 1 || count == steps);
  }
};

struct OutputChart {
  int m, sx, sy;
  explicit OutputChart(int turn) : m(turn / 4), sx(turn % 2 ? 1 : -1), sy(turn % 4 >= 2 ? 1 : -1) {
    need(turn == 4 || turn == 1, "output chart");
  }
  array<int, 3> order() const {
    int left = ii(m), right = jj(m);
    if (sx < 0)
      swap(left, right);
    return {left + 1, right + 1, m + 1};
  }
};

void calc(const double *ct, const double *radius, const double *cfg, int n, const double *x,
          const double *width, int rev, double *data, double *extra, int split, int order, Track &track,
          Monitor &monitor) {
  need(fegetround() == FE_TONEAREST && split > 0 && split <= 32 && order > 0 && order <= P);
  int d = 8 * n;
  Cart c = launch(ball(ct[0], radius[0], 0), ball(ct[1], radius[1], 1), ball(x[d], width[d], 2),
                  ball(x[d + 1], width[d + 1], 3));
  auto init = unpack(encode(c, int(cfg[0]), 0));
  for (int i = 0; i < 8; i++)
    put(init[i], data + i * 20);
  double minb = 10;
  I sum = 0;
  for (int row = 0; row < n - 1; row++) {
    Vec a{};
    for (int k = 0; k < 8; k++)
      a[k] = ball(x[row * 8 + k], width[row * 8 + k], k);
    X u = pack(a);
    D h(cfg[row * 10 + 1]);
    if (row == n - 2)
      h = h + ball(x[d + 2], width[d + 2], -1);
    h = h / D(split);
    need(h.t[0].l > 0 && h.t[9].l > 0, "regular duration");
    for (int j = 0; j < split; j++) {
      X q = tube(u, h);
      binary_ok(q, minb);
      track.step(q, int(cfg[10 * row]));
      X next = jet(u, h, order - 1, false) + jet(q, h, order, true);
      monitor.step(u, next, q, int(cfg[10 * row]), (n - 1) * split);
      u = next;
    }
    need(u.t.t[0].l > 0, "physical duration");
    sum = sum + u.t.t[0];
    int m = cfg[row * 10], k = cfg[(row + 1) * 10];
    // Derivative with respect to total corrected duration, once.
    if (row == n - 2) {
      need(m == k, "terminal change of chart");
      auto time = unpack(field(u));
      for (int i = 0; i < 8; i++)
        put(time[i], extra + 100 + 20 * i);
    }
    if (m != k)
      u = encode(decode(u, m), k, u.t);
    auto ans = unpack(u);
    for (int i = 0; i < 8; i++)
      put(ans[i], data + ((row + 1) * 8 + i) * 20);
  }
  Vec a{};
  for (int i = 0; i < 8; i++)
    a[i] = ball(x[d - 8 + i], width[d - 8 + i], i);
  Cart y = decode(pack(a), int(cfg[10 * (n - 1)]));
  const OutputChart chart(rev);
  int m = chart.m, sx = chart.sx, sy = chart.sy;
  C u = y.q[m] * 1.5, e = y.q[jj(m)] - y.q[ii(m)], p = y.p[m];
  C z = (u * conj(e)) * rcp(norm(e)), r = conj(e) * p;
  need(norm(e).t[0].l > 8);
  put(z.x * sx, extra);
  put(z.y * sy, extra + 20);
  put(dil(y), extra + 40);
  put(r.x * sx, extra + 60);
  put(r.y * sy, extra + 80);
  need(track.sign && !track.dir && track.zone > 0);
  extra[260] = minb;
  extra[261] = sum.l;
  extra[262] = sum.r;
  need(monitor.count == (n - 1) * split && monitor.ends == 2 && monitor.count > 2, "tube count");
  need(track.labels == monitor.labels && monitor.labels.size() == 7, "event monitors");
}
} // namespace
