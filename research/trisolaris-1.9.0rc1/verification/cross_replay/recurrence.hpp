#pragma once
// Signed mass/ratio comparison with unscaled edges and Arb derivative
// enclosures.
#include "../arb_euler/flow.hpp"

namespace {
template <int K> struct Jet {
  B x;
  array<B, K> d;
  Jet() = default;
  Jet(const B &a) : x(a) {}
  Jet(int k) : x(k) {}
  Jet(const B &a, int k) : x(a) {
    if (k < K)
      d[k] = 1;
  }
  B &at(int k) { return k == 0 ? x : d[k - 1]; }
  Jet operator+(const Jet &t) const {
    Jet z(x + t.x);
    for (int j = 0; j < K; j++)
      z.d[j] = d[j] + t.d[j];
    return z;
  }
  Jet operator-(const Jet &t) const {
    Jet z(x - t.x);
    for (int j = 0; j < K; j++)
      z.d[j] = d[j] - t.d[j];
    return z;
  }
  Jet operator*(const Jet &t) const {
    Jet z(x * t.x);
    for (int j = 0; j < K; j++)
      z.d[j] = d[j] * t.x + x * t.d[j];
    return z;
  }
  Jet operator*(const B &t) const {
    Jet z(x * t);
    for (int j = 0; j < K; j++)
      z.d[j] = d[j] * t;
    return z;
  }
  Jet inv() const {
    test(x.positive(), "singular inverse");
    Jet z(1 / x);
    B a = -sq(z.x);
    for (int j = 0; j < K; j++)
      z.d[j] = a * d[j];
    return z;
  }
  Jet root() const {
    Jet z(sqrt(x));
    B a = 1 / (2 * z.x);
    for (int j = 0; j < K; j++)
      z.d[j] = a * d[j];
    return z;
  }
  void addmul(const Jet &a, const Jet &b) {
    arb_addmul(x.a, a.x.a, b.x.a, bits);
    for (int j = 0; j < K; j++) {
      arb_addmul(d[j].a, a.x.a, b.d[j].a, bits);
      arb_addmul(d[j].a, a.d[j].a, b.x.a, bits);
    }
  }
};

template <int K, int N, bool broad = false> struct EdgeFlight {
  static constexpr int count = broad ? 10 : 8;
  using T = Jet<K>;
  using A = array<T, N + 1>;
  using V = array<T, count>;
  static T conv(const A &x, const A &y, int k, int l = 0, int end = 0) {
    T z;
    for (int i = l; i <= k - end; i++)
      z.addmul(x[i], y[k - i]);
    return z;
  }
  struct Force {
    A x, y, sqdist, dist, cube, u, v;
    T inv, half;
    void next(int i, T X, T Y) {
      x[i] = X;
      y[i] = Y;
      sqdist[i] = conv(x, x, i) + conv(y, y, i);
      if (i == 0) {
        dist[0] = sqdist[0].root();
        half = dist[0].inv() * (B(1) / 2);
      } else
        dist[i] = (sqdist[i] - conv(dist, dist, i, 1, 1)) * half;
      cube[i] = conv(sqdist, dist, i);
      if (i == 0)
        inv = cube[0].inv();
      u[i] = (X - conv(cube, u, i, 1)) * inv;
      v[i] = (Y - conv(cube, v, i, 1)) * inv;
    }
    T &at(int i, int j) { return j ? v[i] : u[i]; }
  };
  T a, b, c;
  B step, oneM;
  array<A, count> series;
  Force inner, outer, other;
  A tx, ty, ell, spin;
  EdgeFlight(int a0, int b0, T c0, B dt)
      : a(a0), b(b0), c(c0), step(dt), oneM(B(1) / (a0 + b0)) {}
  void eval(const V &y, B h, int order) {
    for (int j = 0; j < count; j++)
      series[j][0] = y[j];
    for (int i = 0; i < order; i++) {
      auto col = [&](int j) { return series[j][i]; };
      inner.next(i, col(0), col(1));
      if constexpr (broad) {
        // R = q2-q1 and Y = q3 - CM12. Independently integrate the eccentricity
        // vector.
        outer.next(i, col(2) + b * col(0) * oneM, col(3) + b * col(1) * oneM);
        other.next(i, col(2) - a * col(0) * oneM, col(3) - a * col(1) * oneM);
      } else {
        outer.next(i, col(2), col(3));
        other.next(i, col(2) - col(0), col(3) - col(1));
      }
      B s = h / (i + 1);
      for (int j = 0; j < 4; j++)
        series[j][i + 1] = col(j + 4) * s;
      for (int j = 0; j < 2; j++) {
        auto &f = inner.at(i, j);
        auto &g = outer.at(i, j);
        auto &k = other.at(i, j);
        series[j + 4][i + 1] = (c * (k - g) * oneM - f) * s;
        if constexpr (broad)
          series[j + 6][i + 1] =
              (a * g + b * k) * (a + b + c) * (-sq(oneM) * s);
        else
          series[j + 6][i + 1] = ((a + c) * g + b * (k + f)) * (-oneM * s);
      }
      if constexpr (broad) {
        tx[i] = c * (other.u[i] - outer.u[i]) * oneM;
        ty[i] = c * (other.v[i] - outer.v[i]) * oneM;
        ell[i] = conv(series[0], series[5], i) - conv(series[1], series[4], i);
        spin[i] = conv(series[0], ty, i) - conv(series[1], tx, i);
        series[8][i + 1] = (conv(ell, ty, i) + conv(spin, series[5], i)) * s;
        series[9][i + 1] = (conv(ell, tx, i) + conv(spin, series[4], i)) * (-s);
      }
    }
  }
  V tube(const V &y, bool end = false) {
    V z = y;
    B t = end ? B(0).extra(step) : (step / 2).extra(step / 2);
    for (int k = 0; k < 32; k++) {
      eval(z, 1, 1);
      bool ok = true;
      for (int j = 0; j < count; j++)
        for (int i = 0; i <= K; i++) {
          B p = y[j].x;
          if (i)
            p = y[j].d[i - 1];
          auto &dest = z[j].at(i);
          B w = p + t * series[j][1].at(i);
          if (w.inside(dest))
            continue;
          ok = false;
          arb_union(dest.a, p.a, w.a, bits);
          dest = dest.extra(dest.rad() / 3 + B::pow2(-214));
        }
      if (ok)
        return z;
    }
    throw runtime_error("tube inconclusive");
  }
  // Integral of minus the Hamiltonian mass derivative on one leg.
  B action;
  B mass_term(int i) {
    B M = a.x + b.x, H = M + c.x;
    B angular, p1, p2;
    auto speed = [&](int j, int k) {
      return series[6 + j][k].x - b.x * oneM * series[4 + j][k].x;
    };
    for (int k = 0; k <= i; k++) {
      p1 = p1 + outer.x[k].x * outer.u[i - k].x +
           outer.y[k].x * outer.v[i - k].x;
      p2 = p2 + other.x[k].x * other.u[i - k].x +
           other.y[k].x * other.v[i - k].x;
      angular = angular + speed(0, k) * speed(0, i - k) +
                speed(1, k) * speed(1, i - k);
    }
    return step * (a.x * p1 + b.x * p2 + M * M * M * angular / (2 * sq(H))) /
           (i + 1);
  }
  V advance(const V &y, const V &box) {
    eval(box, step, N);
    if constexpr (!broad && K)
      action = action.extra(mass_term(N - 1).upperabs());
    V tail;
    for (int j = 0; j < count; j++)
      tail[j] = series[j][N];
    eval(y, step, N - 1);
    if constexpr (!broad && K)
      for (int i = 0; i < N - 1; i++)
        action = action + mass_term(i);
    for (int j = 0; j < count; j++) {
      T z;
      for (int i = 0; i < N; i++)
        z = z + series[j][i];
      for (int m = 0; m <= K; m++)
        z.at(m) = z.at(m).extra(tail[j].at(m).upperabs());
      tail[j] = z;
    }
    return tail;
  }
};
void emit(string name, B v) {
  test(arb_is_finite(v.a), "nonfinite");
  cout << name << " " << v.dump() << "\n";
}
} // namespace
