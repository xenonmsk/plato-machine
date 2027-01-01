#pragma once
#include "../annuli/jacobi.hpp"
namespace {
// For each coefficient enclose the full integral of -DF(Y+t*e*X) X.
// The auxiliary parameter t is held constant in all jets.
struct Tide {
  Gravity field;
  Series1 dot, dot5, fifth;
  array<D, 2> next(int k, D a, D b, const Series1 &X, const Series1 &Y) {
    field.next(k, a, b);
    dot[k] = conv(field.x, X, k) + conv(field.y, Y, k);
    D rhs = field.w[k];
    for (int j = 1; j <= k; j++)
      rhs = rhs - field.d[j] * fifth[k - j];
    fifth[k] = field.inverse * rhs;
    dot5[k] = conv(dot, fifth, k);
    return {conv(field.x, dot5, k) * 3 - conv(X, field.w, k),
            conv(field.y, dot5, k) * 3 - conv(Y, field.w, k)};
  }
};
struct UniformFlow {
  array<Series1, 8> u;
  array<Gravity, 3> pairs;
  Tide tide;
  D e;
  B r;
  D outer, tidal;
  UniformFlow(B ratio, B d, B M, B alpha)
      : e(D(M, 2) * d), r(ratio), outer(D(M, 2) * D(M, 2) * D(M, 2) * (-1) / 2),
        tidal(outer * (-2) * alpha * sq(r)) {}
  void eval(const Vec &ini, const B &h, int n, bool) {
    for (int j = 0; j < 8; j++)
      u[j][0] = ini[j];
    auto t = e * B(0).extra(B(1) / 2);
    for (int k = 0; k < n; k++) {
      D x = u[0][k], y = u[1][k], a = u[2][k], b = u[3][k] * r;
      auto f = pairs[0].next(k, x, y);
      auto m = pairs[1].next(k, a - e * x / 2, b - e * y / 2);
      auto p = pairs[2].next(k, a + e * x / 2, b + e * y / 2);
      auto g = tide.next(k, a + t * x, b + t * y, u[0], u[1]);
      for (int j = 0; j < 4; j++)
        u[j][k + 1] = u[j + 4][k] * h / (k + 1);
      u[2][k + 1] = u[2][k + 1] * sq(r);
      for (int j = 0; j < 2; j++) {
        u[4 + j][k + 1] = (tidal * g[j] - f[j]) * h / (k + 1);
        u[6 + j][k + 1] =
            (outer * (m[j] + p[j])) * (j ? r : B(1)) * h / (k + 1);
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

} // namespace
