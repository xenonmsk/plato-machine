#include "../annuli/jacobi.hpp"
namespace {
// Masses belong to one command-line process.
B body1, body2, body3, M, H;
struct Engine {
  array<Series1, 8> u;
  array<Gravity, 3> pairs;
  array<B, N + 1> pot;
  D e;
  Engine(B eps) : e(eps, 2) {}
  void eval(const Vec &ini, const B &h, int n, bool need_potential) {
    for (int j = 0; j < 8; j++)
      u[j][0] = ini[j];
    auto e2 = e * e * (body3 / M), e3 = e * e * e * (-H / sq(M));
    for (int k = 0; k <= n; k++) {
      if (k == n && !need_potential)
        break;
      D x = u[0][k], y = u[1][k], a = u[2][k], b = u[3][k];

      auto f = pairs[0].next(k, x, y);
      auto m =
          pairs[1].next(k, a - e * x * (body1 / M), b - e * y * (body1 / M));
      auto p =
          pairs[2].next(k, a + e * x * (body2 / M), b + e * y * (body2 / M));
      if (need_potential)
        pot[k] =
            body1 * body2 * pairs[0].potential(k) +
            e.a * body3 *
                (body2 * pairs[1].potential(k) + body1 * pairs[2].potential(k));
      if (k == n)
        break;
      for (int j = 0; j < 4; j++)
        u[j][k + 1] = u[j + 4][k] * h / (k + 1);

      for (int j = 0; j < 2; j++) {
        u[4 + j][k + 1] = (e2 * (m[j] - p[j]) - f[j]) * h / (k + 1);
        u[6 + j][k + 1] = (e3 * (m[j] * body2 + p[j] * body1)) * h / (k + 1);
      }
    }
  }
  Vec tube(Vec start, B h) {
    Vec enc = start;
    B span = (h / 2).extra(h / 2);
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

struct Bounds {
  B inner = B(10), outer = B(10), spin = B(10), remote = B(10), order = B(10),
    umin = B(1), umax = B(1);
  B initial, finalv;
  Four opposite;

  void geometry(Vec &z, B eps, B h, int sign) {
    for (int i = 0; i < 2; i++) {
      int j = 2 * i;
      B d = sq(z[j].a) + sq(z[j + 1].a);
      B cross = z[j].a * z[j + 5].a - z[j + 1].a * z[j + 4].a;
      B speed = cross / d;
      if (!i) {
        spin = minimum(spin, speed.lower());
        test(h * speed < B(6), "inner angle");
        inner = minimum(inner, sqrt(d).lower());
      } else {
        remote = minimum(remote, (speed * sign).lower());
        test(h * speed * sign < B(3) / 2, "outer angle");
        outer = minimum(
            outer, (sqrt(d) / eps - sqrt(sq(z[0].a) + sq(z[1].a))).lower());
      }
    }
    B x = z[0].a, y = z[1].a, a = z[2].a, b = z[3].a;
    B dx = z[4].a, dy = z[5].a, da = z[6].a, db = z[7].a;
    order = minimum(order, ((x * dy - y * dx) / (sq(x) + sq(y)) -
                            (a * db - b * da) / (sq(a) + sq(b)))
                               .lower());
    test(inner.positive() && outer.positive() && spin.positive() &&
             remote.positive() && order.positive(),
         "winding");
  }
  void range(const array<B, N + 1> &p, B center, B radius, int depth,
             int edge) {
    auto poly = [&](B t, int d) {
      B v;
      for (int k = N; k >= d; --k)
        v = v * t + p[k] * (d == 2 ? k * (k - 1) : (d ? k : 1));
      return v;
    };
    B domain = center.extra(radius);
    B lo, hi;
    auto slope = poly(domain, 1);
    if (!slope.has_zero() || (edge && !poly(domain, 2).has_zero())) {
      auto left = poly(center - radius, 0), right = poly(center + radius, 0);
      lo = minimum(left.lower(), right.lower());
      hi = maximum(left.upperabs(), right.upperabs());
    } else if (depth > 0) {
      range(p, center - radius / 2, radius / 2, depth - 1, edge == -1 ? -1 : 0);
      range(p, center + radius / 2, radius / 2, depth - 1, edge == 1 ? 1 : 0);
      return;
    } else {
      B v = poly(domain, 0);
      lo = v.lower();
      hi = v.upperabs();
    }
    umin = minimum(umin, lo);
    umax = maximum(umax, hi);
  }
};

struct Run {
  Four val;
  Matrix jac{4};
  Bounds bounds;
};
B potential(const Vec &z, B e) {
  B result;
  for (int k : {0, -1, 1}) {
    B relative = (k == 1 ? body2 : -body1) / M;
    B x = k ? z[2].a + z[0].a * e * relative : z[0].a;
    B y = k ? z[3].a + z[1].a * e * relative : z[1].a;
    result =
        result + (k ? e * body3 * (k == 1 ? body1 : body2) : body1 * body2) /
                     sqrt(sq(x) + sq(y));
  }
  return result;
}
Run evaluate(Four c, B sn, B cs, int sign, int steps, bool rigorous) {
  Run res;
  auto [v, w, e, t] = c;
  test(t.positive() && e.positive(), "invalid center");
  B h = t / steps;
  Vec z{1, 0, 1, 0, 0, D(v, 0), 0, D(w, 1)};
  Engine a(e);
  for (int i = 0; i < steps; i++) {
    if (rigorous) {
      auto box = a.tube(z, h);
      res.bounds.geometry(box, e, t, sign);
      a.eval(box, h, N, true);
      Vec tail;
      for (int j = 0; j < 8; j++)
        tail[j] = a.u[j][N];
      B last = a.pot[N];
      a.eval(z, h, N - 1, true);
      a.pot[N] = last;
      if (i == 0) {
        res.bounds.initial = a.pot[0];
        res.bounds.umin = a.pot[0].lower();
        res.bounds.umax = a.pot[0].upperabs();
      }
      res.bounds.range(a.pot, B(1) / 2, B(1) / 2, 12,
                       i == 0 ? -1 : (i == steps - 1 ? 1 : 0));
      for (int j = 0; j < 8; j++) {
        D cur;
        for (int k = 0; k < N; k++)
          cur = cur + a.u[j][k];
        for (int b = 0; b <= 3; b++)
          cur.at(b) = cur.at(b).extra(tail[j].at(b).upperabs());
        z[j] = cur;
      }
    } else {
      a.eval(z, h, N - 1, false);
      for (int j = 0; j < 8; j++) {
        D cur;
        for (int k = 0; k < N; k++)
          cur = cur + a.u[j][k];
        for (int b = 0; b <= 3; b++)
          cur.at(b) = cur.at(b).mid();
        z[j] = cur;
      }
    }
  }
  auto residual = [&](auto f) {
    return array<D, 4>{f(1) * cs - f(0) * sn, f(4) * cs + f(5) * sn,
                       f(3) * cs - f(2) * sn, f(6) * cs + f(7) * sn};
  };
  if (rigorous) {
    test((-z[0].a * cs - z[1].a * sn).positive() &&
             (z[2].a * cs + z[3].a * sn).positive(),
         "side");
    res.bounds.finalv = potential(z, e);
    // Exchange labels 1 and 2 at the second alignment, rotate by
    // minus the terminal angle and renormalize both Jacobi lengths.
    B l = -z[0].a * cs - z[1].a * sn, L = z[2].a * cs + z[3].a * sn;
    res.bounds.opposite = {sqrt(l) * (z[4].a * sn - z[5].a * cs),
                           l * sqrt(l) * (z[7].a * cs - z[6].a * sn) / L,
                           e * l / L, t / (l * sqrt(l))};
  }
  a.eval(z, 1, 1, false);
  auto values = residual([&](int i) { return z[i]; });
  auto rates = residual([&](int i) { return a.u[i][1]; });
  for (int i = 0; i < 4; i++) {
    res.val[i] = values[i].a;
    for (int j = 0; j < 3; j++)
      res.jac.set(i, j, values[i].g[j]);
    res.jac.set(i, 3, rates[i].a);
  }
  return res;
}

void solve(int p, int n, int count, int power) {
  test(p > 0 && p <= 100000 && n != 0 && n >= -p / 8 && n <= p / 8 &&
           count >= 20 && count <= 512 && power >= 48 && power < 148,
       "parameters");
  test(std::gcd(p, abs(n)) == 1, "repeated period");
  int m = p - n, sign = n > 0 ? 1 : -1;
  cout << "half 1 " << int(body1.approx()) << " " << int(body2.approx()) << " "
       << int(body3.approx()) << " " << p << " " << n << " " << count << " "
       << power << " " << bits << " " << N << "\n";
  B pi, sn, cs;
  arb_const_pi(pi.a, bits);
  B angle = pi * n / m;
  arb_sin_cos(sn.a, cs.a, angle.a, bits);
  double r = double(n) / p;
  Four z{1, B::dbl(r), B::dbl(cbrt(M.approx() * r * r / H.approx())),
         (pi + angle).mid()};
  for (int iter = 0; iter < 10; iter++) {
    auto run = evaluate(z, sn, cs, sign, count, false);
    auto C = inverse(run.jac);
    double change = 0;
    for (int i = 0; i < 4; i++) {
      auto err = product(C, run.val, i);
      change = max(change, abs(err.approx()));
      z[i] = (z[i] - err).mid();
    }
    if (change < 1e-25)
      break;
  }
  B rad = B::pow2(-power);
  auto point = evaluate(z, sn, cs, sign, count, true);
  auto C = inverse(point.jac);
  Four domain = z;
  for (auto &u : domain)
    u = u.extra(rad);
  auto run = evaluate(domain, sn, cs, sign, count, true);
  auto L = C * run.jac;
  B eps, delta;
  for (int i = 0; i < 4; i++) {
    eps = maximum(eps, product(C, point.val, i).upperabs());
    B row;
    emit("z" + to_string(i), z[i]);
    emit("res" + to_string(i), point.val[i]);
    for (int j = 0; j < 4; j++) {
      emit("J" + to_string(i) + to_string(j), run.jac.get(i, j));
      emit("C" + to_string(i) + to_string(j), C.get(i, j));
      row = row + (L.get(i, j) - B(i == j)).upperabs();
    }
    delta = maximum(delta, row.upperabs());
  }
  if (!(delta + eps / rad < B(1))) {
    cerr << "delta=" << delta.show() << " defect/r=" << (eps / rad).show()
         << "\n";
    throw runtime_error("inclusion");
  }
  emit("delta", delta);
  emit("defect", eps);
  auto &b = run.bounds;
  emit("inner", b.inner);
  emit("outer", b.outer);
  emit("spin", b.spin);
  emit("remote", b.remote);
  emit("order", b.order);
  emit("umin", b.umin);
  emit("umax", b.umax);
  auto [v, w, e, t] = domain;
  test(b.umin.positive(), "range");
  B E = b.initial -
        (sq(v) * body1 * body2 / 2 + sq(w) * sq(M) * body3 / (sq(e) * H * 2));
  test(E.positive(), "energy");
  emit("sin", sn);
  emit("cos", cs);
  emit("binding", E);
  for (int j = 0; j < 4; ++j)
    emit("swap" + to_string(j), b.opposite[j]);
  emit("U0", b.initial);
  emit("U1", b.finalv);
  emit("period", t * (2 * m) * E * sqrt(E) / sqrt(M));
  cout << "success\n";
}
} // namespace
int main(int argc, char **argv) {
  try {
    test(argc == 8, "expected a b c p n steps radius_bits");
    bits = 224;
    auto integer = [](const string &s) {
      size_t pos = 0;
      int v = stoi(s, &pos);
      test(s == to_string(v) && pos == s.size(), "bad integer");
      return v;
    };
    auto mass = [&](const char *s) {
      int z = integer(s);
      test(z > 0 && z <= 10000, "mass");
      return B(z);
    };
    body1 = mass(argv[1]);
    body2 = mass(argv[2]);
    body3 = mass(argv[3]);
    M = body1 + body2;
    H = M + body3;
    solve(integer(argv[4]), integer(argv[5]), integer(argv[6]),
          integer(argv[7]));
  } catch (const exception &e) {
    cerr << e.what() << "\n";
    return 2;
  }
}
