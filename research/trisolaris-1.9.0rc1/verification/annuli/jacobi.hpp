#pragma once
// Dual variables and Taylor coefficients for the two Jacobi systems.
#include "../arb_euler/flow.hpp"
#include <numeric>
namespace {
#ifdef TRISOLARIS_LONG_WINDING
constexpr int N = 40;
#else
constexpr int N = 22;
#endif
struct D {
  B a;
  array<B, 3> g;
  D() = default;
  D(const B &b) : a(b) {}
  D(int n) : a(n) {}
  D(const B &b, int i) : a(b) { g[i] = 1; }
  D operator+(const D &y) const {
    D z(a + y.a);
    for (int i = 0; i < 3; i++)
      z.g[i] = g[i] + y.g[i];
    return z;
  }
  D operator-(const D &y) const {
    D z(a - y.a);
    for (int i = 0; i < 3; i++)
      z.g[i] = g[i] - y.g[i];
    return z;
  }
  D operator*(const D &y) const {
    D z(a * y.a);
    for (int i = 0; i < 3; i++)
      z.g[i] = g[i] * y.a + a * y.g[i];
    return z;
  }
  D operator*(const B &y) const {
    D z(a * y);
    for (int i = 0; i < 3; i++)
      z.g[i] = g[i] * y;
    return z;
  }
  D operator*(int n) const { return *this * B(n); }
  D operator/(int n) const {
    D z(a / n);
    for (int i = 0; i < 3; i++)
      z.g[i] = g[i] / n;
    return z;
  }
  D inv() const {
    test(a.positive(), "denominator");
    D z(1 / a);
    B d = -sq(z.a);
    for (int i = 0; i < 3; i++)
      z.g[i] = g[i] * d;
    return z;
  }
  D power() const {
    D z(1 / (a * sqrt(a)));
    B d = -z.a * 3 / (a * 2);
    for (int i = 0; i < 3; i++)
      z.g[i] = g[i] * d;
    return z;
  }
  B &at(int k) { return k ? g[k - 1] : a; }
};
using Vec = array<D, 8>;
using Four = array<B, 4>;
using Series1 = array<D, N + 1>;

D conv(const Series1 &a, const Series1 &b, int k) {
  D r;
  for (int j = 0; j <= k; j++)
    r = r + a[j] * b[k - j];
  return r;
}

struct Gravity {
  Series1 x, y, d, w;
  D inverse;
  array<D, 2> next(int k, D u, D v) {
    x[k] = u;
    y[k] = v;
    d[k] = conv(x, x, k) + conv(y, y, k);
    if (k == 0) {
      inverse = d[0].inv();
      w[0] = d[0].power();
    } else {
      D sum;
      for (int i = 1; i <= k; i++)
        sum = sum + d[i] * w[k - i] * (-2 * k - i);
      w[k] = inverse * sum / (2 * k);
    }
    return {conv(x, w, k), conv(y, w, k)};
  }
  B potential(int k) {
    B z;
    for (int i = 0; i <= k; i++)
      z = z + d[i].a * w[k - i].a;
    return z;
  }
};
template <bool Scaled> struct JetEngine {
  array<Series1, 8> u;
  array<Gravity, 3> pairs;
  array<B, N + 1> pot;
  D e;
  B r;
  D outer;
  D mass = 1;
  JetEngine(B eps) : e(eps, 2) {}
  JetEngine(B ratio, B d, B M)
      : e(D(M, 2) * d), r(ratio),
        outer(D(M, 2) * D(M, 2) * D(M, 2) * (-1) / 2) {}
  void eval(const Vec &ini, const B &h, int n, bool need_potential) {
    for (int j = 0; j < 8; j++)
      u[j][0] = ini[j];
    auto e2 = e * e / 2, e3 = e2 * e * (-3) / 2;
    if constexpr (!Scaled) {
      e3 = e2 * e * (D(2) + mass) * (-1) / 2;
      e2 = e2 * mass;
    }
    for (int k = 0; k <= n; k++) {
      if (k == n && !need_potential)
        break;
      D x = u[0][k], y = u[1][k], a = u[2][k], b = u[3][k];
      if constexpr (Scaled)
        b = b * r;
      auto f = pairs[0].next(k, x, y);
      auto m = pairs[1].next(k, a - e * x / 2, b - e * y / 2);
      auto p = pairs[2].next(k, a + e * x / 2, b + e * y / 2);
      if (need_potential)
        pot[k] = pairs[0].potential(k) +
                 mass.a * e.a * (pairs[1].potential(k) + pairs[2].potential(k));
      if (k == n)
        break;
      for (int j = 0; j < 4; j++)
        u[j][k + 1] = u[j + 4][k] * h / (k + 1);
      if constexpr (Scaled)
        u[2][k + 1] = u[2][k + 1] * sq(r);
      for (int j = 0; j < 2; j++) {
        u[4 + j][k + 1] = (e2 * (m[j] - p[j]) - f[j]) * h / (k + 1);
        if constexpr (Scaled)
          u[6 + j][k + 1] =
              (outer * (m[j] + p[j])) * (j ? r : B(1)) * h / (k + 1);
        else
          u[6 + j][k + 1] = (e3 * (m[j] + p[j])) * h / (k + 1);
      }
    }
  }
  Vec tube(Vec start, B h, bool symmetric = false) {
    Vec enc = start;
    B span = symmetric ? B(0).extra(h) : (h / 2).extra(h / 2);
    for (int it = 0; it < 24; it++) {
      eval(enc, 1, 1, false);
      bool covered = true;
      for (int i = 0; i < 8; i++)
        for (int j = 0; j <= 3; j++) {
          B guess = start[i].at(j) + span * u[i][1].at(j);
          B &x = enc[i].at(j);
          if (!guess.inside(x)) {
            covered = false;
            B pad = guess.rad() / 4 + B::pow2(12 - bits);
            arb_union(x.a, guess.a, start[i].at(j).a, bits);
            x = x.extra(pad);
          }
        }
      if (covered)
        return enc;
    }
    throw runtime_error("unresolved tube");
  }
};

Matrix inverse(const Matrix &z) {
  Matrix tmp(4), out(4);
  test(arb_mat_inv(tmp.m, z.m, bits), "singular Jacobian");
  for (int i = 0; i < 4; i++)
    for (int j = 0; j < 4; j++)
      out.set(i, j, tmp.get(i, j).mid());
  return out;
}
B product(const Matrix &m, const Four &y, int i) {
  B x;
  for (int j = 0; j < 4; j++)
    x = x + m.get(i, j) * y[j];
  return x;
}
void emit(string key, const B &x) {
  test(arb_is_finite(x.a), "nonfinite");
  cout << key << " " << x.dump() << "\n";
}

} // namespace
