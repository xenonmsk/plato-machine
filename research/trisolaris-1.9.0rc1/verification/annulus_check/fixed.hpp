#pragma once
// Independent fixed-point integration of two unscaled directed edges.
#include <algorithm>
#include <array>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {
using std::array;
using std::max;
using std::min;
using I = _BitInt(256);
using W = _BitInt(512);
constexpr int precision = 202;
constexpr I S = I(1) << precision;
constexpr I limit = I(1) << 252;
constexpr int steps = 64;
void check(bool good, const char *msg) {
  if (!good)
    throw std::runtime_error(msg);
}
I ab(I a) { return a < 0 ? -a : a; }
I hex_input() {
  std::string x;
  std::cin >> x;
  check(!x.empty() && x.size() <= 63, "input width");
  size_t j = x[0] == '-';
  check(j < x.size(), "input number");
  I v = 0;
  for (; j < x.size(); j++) {
    size_t b = std::string("0123456789abcdef").find(x[j]);
    check(b < 16, "input digit");
    v = 16 * v + b;
  }
  return x[0] == '-' ? -v : v;
}
std::string hex(I a) {
  if (a < 0)
    return "-" + hex(-a);
  std::string s;
  do {
    s = "0123456789abcdef"[int(a & 15)] + s;
    a >>= 4;
  } while (a);
  return s;
}
I down(W a) {
  // Floor without a signed shift on a negative integer.
  W z = a < 0 ? -((-a + S - 1) >> precision) : (a >> precision);
  check(z > -limit && z < limit, "fixed-point product overflow");
  return I(z);
}
I isqrt(I a) {
  check(a > 0, "nonpositive squared distance");
  W x = W(a) * S;
  I lo = 0, hi = I(1) << 228;
  while (lo + 1 < hi) {
    I t = (lo + hi) / 2;
    if (W(t) * t <= x)
      lo = t;
    else
      hi = t;
  }
  return lo;
}
I reciprocal(I a) {
  check(a > 0, "nonpositive divisor");
  W target = W(S) * S;
  I lo = 0, hi = limit;
  check(W(hi) * a > target, "inverse overflow");
  while (lo + 1 < hi) {
    I t = (lo + hi) / 2;
    if (W(t) * a <= target)
      lo = t;
    else
      hi = t;
  }
  return lo;
}
struct B {
  I l = 0, r = 0;
  B() = default;
  B(int n) : l(S * n), r(l) {}
  B(I a, I b) : l(a), r(b) {
    check(l <= r && l > -limit && r < limit, "invalid interval");
  }
  B operator+(B b) const { return {l + b.l, r + b.r}; }
  B operator-(B b) const { return {l - b.r, r - b.l}; }
  B operator-() const { return {-r, -l}; }
  B operator*(B b) const {
    W ll = W(l) * b.l, rr = W(r) * b.r;
    if (l >= 0 && b.l >= 0)
      return {down(ll), -down(-rr)};
    if (r <= 0 && b.r <= 0)
      return {down(rr), -down(-ll)};
    W lr = W(l) * b.r, rl = W(r) * b.l;
    return {down(min(min(ll, rr), min(lr, rl))),
            -down(-max(max(ll, rr), max(lr, rl)))};
  }
  B operator/(int n) const {
    check(n > 0, "nonpositive integer");
    auto floor_by = [&](I a) { return a < 0 ? -((-a + n - 1) / n) : a / n; };
    return {floor_by(l), -floor_by(-r)};
  }
  B inv() const { return {reciprocal(r), reciprocal(l) + 1}; }
  B root() const { return {isqrt(l), isqrt(r) + 1}; }
  I magnitude() const { return max(ab(l), ab(r)); }
  bool inside(B a) const { return a.l < l && r < a.r; }
};
B read() {
  auto x = hex_input();
  auto y = hex_input();
  return B(x, y);
}
void write(B b) { std::cout << hex(b.l) << " " << hex(b.r) << "\n"; }
inline B sq(B b) { return b * b; }

template <int m> struct V {
  array<B, m> b;
  V() = default;
  V(B x, int col = 0) {
    b[0] = x;
    if (col > 0 && col < m)
      b[col] = 1;
  }
  V(int x) : V(B(x)) {}
  B val() const { return b[0]; }
  V operator+(V y) const {
    V t;
    for (int i = 0; i < m; i++)
      t.b[i] = b[i] + y.b[i];
    return t;
  }
  V operator-(V y) const {
    V t;
    for (int i = 0; i < m; i++)
      t.b[i] = b[i] - y.b[i];
    return t;
  }
  V operator*(V y) const {
    V t(val() * y.val());
    for (int i = 1; i < m; i++)
      t.b[i] = val() * y.b[i] + b[i] * y.val();
    return t;
  }
  V operator*(B y) const {
    V t;
    for (int i = 0; i < m; i++)
      t.b[i] = b[i] * y;
    return t;
  }
  V operator/(int y) const {
    V t;
    for (int i = 0; i < m; i++)
      t.b[i] = b[i] / y;
    return t;
  }
  V inv() const {
    V t(val().inv());
    B d = -sq(t.val());
    for (int i = 1; i < m; i++)
      t.b[i] = d * b[i];
    return t;
  }
  V root() const {
    V t(val().root());
    B d = t.val().inv() / 2;
    for (int i = 1; i < m; i++)
      t.b[i] = d * b[i];
    return t;
  }
};

template <int m, int N, bool uniform = false> struct Flow {
  using T = V<m>;
  using Series = array<T, N + 1>;
  using State = array<T, 8>;
  struct Pair {
    Series x, y, d, u, w, z;
    array<T, 2> term(T a, T b, int k) {
      x[k] = a;
      y[k] = b;
      T r;
      for (int j = 0; j <= k; j++)
        r = r + (x[j] * x[k - j] + y[j] * y[k - j]);
      if (k == 0) {
        d[0] = r.root();
        u[0] = d[0].inv();
      } else {
        for (int j = 1; j < k; j++)
          r = r - d[j] * d[k - j];
        d[k] = r * u[0] / 2;
        T s;
        for (int j = 1; j <= k; j++)
          s = s - d[j] * u[k - j];
        u[k] = s * u[0];
      }
      T a2, a3, fx, fy;
      for (int j = 0; j <= k; j++)
        a2 = a2 + u[j] * u[k - j];
      w[k] = a2;
      for (int j = 0; j <= k; j++)
        a3 = a3 + w[j] * u[k - j];
      z[k] = a3;
      for (int j = 0; j <= k; j++) {
        fx = fx + z[j] * x[k - j];
        fy = fy + z[j] * y[k - j];
      }
      return {fx, fy};
    }
  };
  Pair P, Q, R;
  B ratio;
  T eps, outer, weight, sum_inv;
  Series Y0, Y1, sumd, dotu, uu, paircube, slopeq, quot;
  static T conv(const Series &a, const Series &b, int k) {
    T v;
    for (int j = 0; j <= k; j++)
      v = v + a[j] * b[k - j];
    return v;
  }
  // Divided difference of the exterior forces without dividing by epsilon.
  array<T, 2> difference(int k, T a, T b) {
    Y0[k] = a;
    Y1[k] = b;
    sumd[k] = Q.d[k] + R.d[k];
    dotu[k] = conv(Y0, P.x, k) + conv(Y1, P.y, k);
    uu[k] = conv(Q.u, R.u, k);
    paircube[k] = Q.w[k] + R.w[k] + uu[k];
    slopeq[k] = conv(uu, paircube, k);
    T top = conv(dotu, slopeq, k) * B(2);
    for (int j = 1; j <= k; j++)
      top = top - sumd[j] * quot[k - j];
    if (k == 0)
      sum_inv = sumd[0].inv();
    quot[k] = top * sum_inv;
    T v = conv(Y0, quot, k), w = conv(Y1, quot, k);
    for (int j = 0; j <= k; j++) {
      T z = (Q.z[j] + R.z[j]) / 2;
      v = v - z * P.x[k - j];
      w = w - z * P.y[k - j];
    }
    return {v, w};
  }
  array<State, N + 1> c;
  B potential(int i) { return P.u[i].val() + Q.u[i].val() + R.u[i].val(); }
  void expand(const State &x, B h, int last, bool potential_tail = false) {
    c[0] = x;
    for (int k = 0; k < last + int(potential_tail); k++) {
      auto &a = c[k];
      auto f = P.term(a[0], a[1], k);
      if constexpr (uniform) {
        T c1 = a[2] * sq(ratio) + T(int(k == 0)), c2 = a[3] * ratio;
        auto plus = Q.term(c1 + eps * a[0] / 2, c2 + eps * a[1] / 2, k);
        auto minus = R.term(c1 - eps * a[0] / 2, c2 - eps * a[1] / 2, k);
        if (k == last)
          break;
        auto diff = difference(k, c1, c2);
        auto &v = c[k + 1];
        for (int j = 0; j < 4; j++)
          v[j] = a[4 + j] * h / (k + 1);
        for (int j = 0; j < 2; j++) {
          v[4 + j] = (weight * diff[j] - f[j]) * h / (k + 1);
          v[6 + j] =
              (outer * (minus[j] + plus[j])) * (j ? ratio : B(1)) * h / (k + 1);
        }
      } else {
        auto g = Q.term(a[2], a[3], k);
        auto l = R.term(a[2] - a[0], a[3] - a[1], k);
        if (k == last)
          break;
        auto &v = c[k + 1];
        for (int j = 0; j < 4; j++)
          v[j] = a[4 + j] * h / (k + 1);
        for (int j = 0; j < 2; j++) {
          v[4 + j] = ((l[j] - g[j]) / 2 - f[j]) * h / (k + 1);
          v[6 + j] = (T(0) - g[j] - (l[j] + f[j]) / 2) * h / (k + 1);
        }
      }
    }
  }
  State cover(const State &x, B h) {
    State box = x;
    B span(min(I(0), h.l), max(I(0), h.r));
    for (int j = 0; j < 32; j++) {
      expand(box, B(1), 1);
      bool ok = true;
      for (int i = 0; i < 8; i++)
        for (int k = 0; k < m; k++) {
          B &b = box[i].b[k];
          B need = x[i].b[k] + span * c[1][i].b[k];
          if (!need.inside(b)) {
            ok = false;
            I grow = (need.r - need.l) / 5 + 128;
            b = B(min(b.l, need.l) - grow, max(b.r, need.r) + grow);
          }
        }
      if (ok)
        return box;
    }
    throw std::runtime_error("tube not closed");
  }

  I clearance = 2 * S, spin = 2 * S, slope = 2 * S, curvature = 2 * S;
  void geometry(const State &z, int sign, B duration) {
    B x = z[0].val(), y = z[1].val(), dx = z[4].val(), dy = z[5].val();
    B a = z[2].val() - x / 2, b = z[3].val() - y / 2;
    B da = z[6].val() - dx / 2, db = z[7].val() - dy / 2;
    B inner = sq(x) + sq(y), outer = sq(a) + sq(b);
    B forward = x * dy - y * dx, remote = (a * db - b * da) * B(sign);
    B guard = outer - inner / 4;
    clearance = min(clearance, min(inner.l, guard.l));
    spin = min(spin, min(forward.l, remote.l));
    check(clearance > 0 && spin > 0, "winding or separation");
    check((inner * B(3) - duration * forward).l > 0 &&
              (outer * B(3) / 2 - duration * remote).l > 0,
          "angle");
  }
  void check_potential(int i, B tail) {
    bool end = i == 0 || i == steps - 1;
    int d = end ? 2 : 1;
    B v;
    for (int j = N; j >= d; j--) {
      B a = j == N ? tail : potential(j);
      v = v * B(0, S) + a * B(end ? j * (j - 1) : j);
    }
    // The potential decreases from collinearity to orthogonality.
    if (i != steps - 1)
      v = -v;
    check(v.l > 0, "nonmonotone");
    I &margin = end ? curvature : slope;
    margin = min(margin, v.l);
  }
  array<T, 4> residual(const State &z, B t) {
    return {z[0] + z[1] * t, z[5] - z[4] * t,
            z[3] - z[1] / 2 - (z[2] - z[0] / 2) * t,
            z[6] - z[4] / 2 + (z[7] - z[5] / 2) * t};
  }
  void run(array<B, 4> center, B tangent, int sign) {
    T v(center[0], 1), w(center[1], 2), e(center[2], 3);
    State z{1, 0, e.inv() + T(1) / 2, 0, 0, v, 0, w * e.inv() + v / 2};
    B duration = center[3], h = duration / steps;
    check(h.l > 0 && center[2].l > 0, "bad initial state");
    for (int i = 0; i < steps; i++) {
      State tube = cover(z, h);
      if constexpr (m > 1)
        geometry(tube, sign, duration);
      expand(tube, h, N, m > 1);
      State tail = c[N];
      B last;
      if constexpr (m > 1)
        last = potential(N);
      expand(z, h, N - 1, m > 1);
      if constexpr (m > 1)
        check_potential(i, last);
      z = tail;
      for (int k = N - 1; k >= 0; k--)
        for (int j = 0; j < 8; j++)
          z[j] = z[j] + c[k][j];
    }
    auto f = residual(z, tangent);
    if constexpr (m == 1) {
      for (auto y : f)
        write(y.val());
    } else {
      expand(z, B(1), 1);
      auto tau = residual(c[1], tangent);
      for (int i = 0; i < 4; i++) {
        for (int j = 1; j < 4; j++)
          write(f[i].b[j]);
        write(tau[i].val());
      }
      for (int j = 0; j < 4; j++)
        write(z[j].val());
      for (auto a : {clearance, spin, slope, curvature})
        write(B(a, a));
    }
  }
};
} // namespace
