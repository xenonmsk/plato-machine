// Taylor expansion in unit step time. Scale each relative vector by a
// separate power of two. Time differentiation uses the original h.
#pragma once
#include "fixed.hpp"
namespace fast {
constexpr int Aij[3][3] = {{-2, -1, -1}, {-1, -2, 1}, {-1, 1, -2}};
template <int L> struct PairJet {
  using R = F<L>;
  Poly<L> q[2], d, b, c, xx, xy, kernel[3], force[2];
  R inv;
  double q_tail[2], kernel_tail[3];
  R power(int k, const Poly<L> &w, int weight) {
    R v = R::zero();
#ifdef TRISOLARIS_ORIGINAL
    for (int i = 1; i <= k; i++)
      v.addmul(d[i] * (2 * k + weight * i), w[k - i]);
#else
    if (weight == 1)
      accumulate_poly<L, 1>(v, d, w, k);
    else
      accumulate_poly<L, 3>(v, d, w, k);
#endif
    v.close();
    return -v * inv / (2 * k);
  }
  template <bool Jac> void make(int k) {
    auto &x = q[0], &y = q[1];
    R a = dot(x, x, k);
    d[k] = a + dot(y, y, k);
    if (k) {
      b[k] = power(k, b, 1);
      if constexpr (Jac)
        c[k] = power(k, c, 3);
    } else {
      auto z = d[0].out();
      inv = R::from(1 / z);
      b[0] = R::from(1 / (z * sqrt(z)));
      if constexpr (Jac)
        c[0] = b[0] * inv;
    }
    for (int u = 0; u < 2; u++)
      force[u][k] = dot(b, q[u], k);
    if constexpr (Jac) {
      xx[k] = a;
      xy[k] = dot(x, y, k);
      kernel[0][k] = b[k] - dot(c, xx, k) * 3;
      kernel[1][k] = dot(c, xy, k) * (-3);
      kernel[2][k] = -b[k] - kernel[0][k];
    }
  }
  Norm X[2], D, B3;
  void norms(int n) {
    for (int u = 0; u < 2; u++)
      X[u].init(n, [&](int k) { return q[u][k].absup(); });
    D.init(n, [&](int k) { return d[k].absup(); });
    B3.init(n, [&](int k) { return b[k].absup(); });
  }
  double high_product(int n, const Norm &a, const Norm &b, double ha,
                      double hb) const {
    return up(a.high(n, b) + a.sum[0] * hb + ha * (b.sum[0] + hb));
  }
  // For a specified bound on position coefficients from n+2,
  // bound all omitted powers by summing the recurrence absolutely.
  double tail(int n, double bound, bool jac) {
    double qx = up(q[0][n].absup() + q[0][n + 1].absup() + bound);
    double qy = up(q[1][n].absup() + q[1][n + 1].absup() + bound);
    double x2 = high_product(n, X[0], X[0], qx, qx);
    double d2 = up(x2 + high_product(n, X[1], X[1], qy, qy));
    auto inverse_tail = [&](const Norm &W, double p) {
      const double scale = up(inv.absup() * p);
      double g = up(scale * (D.sum[1] + d2));
      test(g < .98, "majorant ratio");
      double a = up(scale * (D.high(n, W) + d2 * W.sum[0]));
      return up(a / (1 - g));
    };
    double hb = inverse_tail(B3, 1.5);
    double f = max(high_product(n, B3, X[0], hb, qx),
                   high_product(n, B3, X[1], hb, qy));
    if (jac) {
      Norm C, XX, XY;
      C.init(n, [&](int i) { return c[i].absup(); });
      XX.init(n, [&](int i) { return xx[i].absup(); });
      XY.init(n, [&](int i) { return xy[i].absup(); });
      double hc = inverse_tail(C, 2.5);
      double xy_tail = high_product(n, X[0], X[1], qx, qy);
      kernel_tail[0] = up(hb + 3 * high_product(n, C, XX, hc, x2));
      kernel_tail[1] = up(3 * high_product(n, C, XY, hc, xy_tail));
      kernel_tail[2] = up(hb + kernel_tail[0]);
    }
    return f;
  }
};
struct Units {
  B length[3];
  B ratio[3][3];
  explicit Units(const State &s, const B &h) {
    for (int i = 0; i < 3; i++) {
      auto v = [&](int k) { return i == 2 ? s[k] - s[k + 2] : s[i * 2 + k]; };
      double r = hypot(v(0).approx(), v(1).approx());
      test(r > 1.e-20 && isfinite(r), "length scale");
      length[i] = B::pow2(ilogb(r));
    }
    for (int i = 0; i < 3; i++)
      for (int j = 0; j < 3; j++)
        ratio[i][j] = sq(h) / (length[i] * sq(length[j]));
  }
};
template <int L, bool Jac> struct Expansion {
  using R = F<L>;
  PairJet<L> p[3];
  R scale[3][3];
  double kv[3];
  Poly<L> g[4][4], dq[4][8];
  double gt[4][4];
  void init(const State &s, const B &h, const Units &U) {
    for (int i = 0; i < 3; i++) {
      for (int j = 0; j < 3; j++)
        scale[i][j] = R::from(U.ratio[i][j]);
      for (int j = 0; j < 2; j++) {
        auto v = [&](int k) { return i == 2 ? s[k] - s[k + 2] : s[i * 2 + k]; };
        p[i].q[j][0] = R::from(v(j) / U.length[i]);
        p[i].q[j][1] = R::from(h * v(4 + j) / U.length[i]);
      }
    }
    if constexpr (Jac)
      for (int i = 0; i < 4; i++)
        for (int j = 0; j < 8; j++) {
          dq[i][j][0] = R::integer(i == j);
          dq[i][j][1] = R::integer(i + 4 == j);
        }
  }
  void expand(int n) {
    for (int k = 0; k < n; k++) {
      for (auto &a : p)
        a.template make<Jac>(k);
      for (int i = 0; i < 3; i++)
        for (int j = 0; j < 2; j++) {
          R v = R::zero();
          for (int l = 0; l < 3; l++)
            v.addmul(scale[i][l], p[l].force[j][k] * Aij[i][l]);
          v.close();
          p[i].q[j][k + 2] = v / (k + 1) / (k + 2);
        }
      if constexpr (Jac) {
        for (int i = 0; i < 2; i++)
          for (int j = 0; j < 2; j++) {
            int a = i + j;
            R w = scale[2][2] * p[2].kernel[a][k],
              u = scale[0][0] * p[0].kernel[a][k],
              v = scale[1][1] * p[1].kernel[a][k];
            g[i][j][k] = u * (-2) - w;
            g[i][j + 2][k] = w - v;
            g[i + 2][j][k] = w - u;
            g[i + 2][j + 2][k] = v * (-2) - w;
          }
        for (int i = 0; i < 4; i++)
          for (int j = 0; j < 8; j++) {
            R z = R::zero();
#ifdef TRISOLARIS_ORIGINAL
            for (int d = 0; d < 4; d++)
              for (int b = 0; b <= k; b++)
                z.addmul(g[i][d][b], dq[d][j][k - b]);
#else
            for (int d = 0; d < 4; d++)
              accumulate_poly<L>(z, g[i][d], dq[d][j], k);
#endif
            z.close();
            dq[i][j][k + 2] = z / (k + 1) / (k + 2);
          }
      }
    }
  }
  void residual(int n) {
    for (auto &a : p)
      a.norms(n);
    double q = 0;
    bool covered = false;
    for (int loop = 0; loop < 15; loop++) {
      double f[3];
      for (int l = 0; l < 3; l++)
        f[l] = p[l].tail(n, q, false);
      double y = 0;
      for (int i = 0; i < 3; i++) {
        double e = 0;
        for (int l = 0; l < 3; l++)
          e += abs(Aij[i][l]) * scale[i][l].absup() * f[l];
        kv[i] = up(e / (n + 1));
        y = max(y, up(kv[i] / (n + 2)));
      }
      if (y <= q) {
        covered = true;
        break;
      }
      q = up(y * 1.25);
    }
    test(covered, "position tail");
    if constexpr (Jac) {
      for (auto &a : p)
        a.tail(n, q, true);
      for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2; j++) {
          double u = up(scale[0][0].absup() * p[0].kernel_tail[i + j]);
          double v = up(scale[1][1].absup() * p[1].kernel_tail[i + j]);
          double w = up(scale[2][2].absup() * p[2].kernel_tail[i + j]);
          gt[i][j] = up(2 * u + w);
          gt[i][j + 2] = up(v + w);
          gt[i + 2][j] = up(u + w);
          gt[i + 2][j + 2] = up(2 * v + w);
        }
    }
  }

  // Return the Taylor sum and its derivative in unit step time.
  static pair<B, B> endpoint(int n, const Poly<L> &x, double vt) {
    R a = x[0], b = R::zero();
    for (int k = 1; k <= n + 1; k++) {
      a = a + x[k];
      b = b + x[k] * k;
    }
    return {a.out().extra(B::dbl(up(vt / (n + 2)))), b.out().extra(B::dbl(vt))};
  }
  void position(const State &in, State &out, const B &h, const Units &u, int n,
                bool rigorous) {
    init(in, h, u);
    expand(n);
    if (rigorous)
      residual(n);
    else
      kv[0] = kv[1] = 0;
    for (int i = 0; i < 4; i++) {
      int a = i / 2;
      auto v = endpoint(n, p[a].q[i % 2], kv[a]);
      out[i] = v.first * u.length[a];
      out[4 + i] = (v.second * u.length[a]) / h;
    }
  }
  void tangent(const State &in, Matrix &local, const B &h, const Units &u,
               int n, bool rigorous) {
    init(in, h, u);
    expand(n);
    double tail = 0;
    if (rigorous) {
      residual(n);
      Norm H[4][4], U[4];
      double w[4];
      for (int i = 0; i < 4; i++) {
        U[i].init(n, [&](int k) {
          double m = 0;
          for (int j = 0; j < 8; j++)
            m = max(m, dq[i][j][k].absup());
          return m;
        });
        w[i] = 0;
        for (int j = 0; j < 8; j++)
          w[i] = max(w[i], up(dq[i][j][n].absup() + dq[i][j][n + 1].absup()));
      }
      double base = 0, factor = 0;
      for (int i = 0; i < 4; i++) {
        double b = 0, s = 0;
        for (int j = 0; j < 4; j++) {
          auto &z = H[i][j];
          z.init(n, [&](int k) { return g[i][j][k].absup(); });
          b += z.high(n, U[j]) + gt[i][j] * U[j].sum[0] +
               (z.sum[0] + gt[i][j]) * w[j];
          s += z.sum[0] + gt[i][j];
        }
        base = max(base, up(b));
        factor = max(factor, up(s / ((n + 1) * (n + 2))));
      }
      test(factor < .5, "variational tail");
      tail = up(base / ((1. - factor) * (n + 1)));
    }
    for (int i = 0; i < 4; i++)
      for (int j = 0; j < 8; j++) {
        auto v = endpoint(n, dq[i][j], tail);
        local.set(i, j, j < 4 ? v.first : v.first * h);
        local.set(i + 4, j, j < 4 ? v.second / h : v.second);
      }
  }
};
template <int L, int G> struct Engine {
  Expansion<L, false> point;
  Expansion<G, true> lin;
  void step(Trajectory &orbit, const B &h, bool rigorous, bool deriv) {
    Units u(orbit.center, h);
    State box;
    if (rigorous) {
      box = orbit.range();
      State z;
      Geometry geom = tube(z, box, (h / 2).extra(h / 2));
      orbit.guard(geom, z);
    } else
      box = orbit.center;
    State result;
    point.position(orbit.center, result, h, u, degree, rigorous);
    Matrix local;
    if (deriv) {
      lin.tangent(box, local, h, u, variational, rigorous);
      local.set(8, 8, B(1));
    }
    for (int i = 0; i < 8; i++) {
      orbit.center[i] = result[i].mid();
      if (deriv && rigorous)
        local.set(i, 8, B(0).extra(result[i].rad()));
    }
    if (deriv) {
      if (rigorous)
        orbit.accumulated =
            orbit.chain.append(local * orbit.accumulated_initial());
      else {
        orbit.accumulated = local * orbit.accumulated;
        for (int i = 0; i < 8; i++)
          for (int j = 0; j < 8; j++)
            orbit.accumulated.set(i, j, orbit.accumulated.get(i, j).mid());
      }
    }
  }
};
inline Flight integrate(const State &initial, const State &radii,
                        const B &duration, const B &time_radius, bool end_brake,
                        bool rigorous, bool deriv) {
  test(std::fegetround() == FE_TONEAREST, "round-to-nearest required");
  test(degree <= 110 && variational <= 110 && fraction <= .17,
       "order or fraction");
  auto tr = time_radius.upperabs();
  test(tr < duration, "duration overlaps zero");
  Trajectory orbit(initial, radii);
  B left = duration;
  Flight f;
  f.steps = 0;
  static auto normal = make_unique<Engine<4, 3>>();
  static auto deep = make_unique<Engine<5, 3>>();
  static auto extra = make_unique<Engine<6, 4>>();
  static auto quick = make_unique<Engine<3, 2>>();
  while (true) {
    double h = orbit.scale();
    test(isfinite(h) && h > 1e-16, "step underflow");
    bool last = left.approx() <= h * 1.03;
    B step = last ? left : B::dbl(h);
    test(step.positive(), "nonpositive step");
    if (bits <= 170)
      quick->step(orbit, step, rigorous, deriv);
    else if (bits <= 236)
      normal->step(orbit, step, rigorous, deriv);
    else if (bits <= 308)
      deep->step(orbit, step, rigorous, deriv);
    else
      extra->step(orbit, step, rigorous, deriv);
    test(++f.steps < 100000, "step limit");
    if (last)
      break;
    left = left - step;
  }
  if (!rigorous) {
    f.point = orbit.center;
    if (deriv) {
      f.rhs = field(f.point).f;
      for (int i = 0; i < 8; i++)
        for (int j = 0; j < 8; j++)
          f.jac[i][j] = orbit.accumulated.get(i, j);
    }
    return f;
  }
  auto terminal = tube(f.box, orbit.range(), B(0).extra(tr));
  orbit.guard(terminal, f.box);
  if (end_brake)
    test(terminal.dilation_prime < B(0), "unresolved terminal brake");
  else {
    // D=0 at every exact join. If D' < 0 on a final suffix,
    // no earlier instant there can be at rest.
    bool moving = false;
    for (int i = 4; i < 8; i++)
      moving |= !f.box[i].has_zero();
    test(moving, "possible rest at an interior joint");
  }
  B a = tr * maximum(B(1), norm(terminal.g));
  test(a < B(1) / 2, "terminal time interval too large");
  f.point = orbit.point();
  f.distance = sqrt(orbit.closest2).lower();
  f.rhs = terminal.f;
  for (int j = 0; j < 8; j++) {
    B col;
    for (int i = 0; i < 8; i++)
      col = maximum(col, orbit.accumulated.get(i, j).upperabs());
    for (int i = 0; i < 8; i++)
      f.jac[i][j] = orbit.accumulated.get(i, j).extra(a * 2 * col);
  }
  test(f.distance.positive(), "nonpositive distance");
  return f;
}
} // namespace fast
