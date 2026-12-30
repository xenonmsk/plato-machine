#include "jacobi.hpp"
namespace {
using Engine = JetEngine<false>;
struct Bounds {
  B inner = B(10), outer = B(10), spin = B(10), remote = B(10), order = B(10),
    peak = B(10), slope = B(10);
  B initial, finalv;
  int direction = 0;
  void geometry(Vec &z, B eps, B h, int sign) {
    for (int i = 0; i < 2; i++) {
      int j = 2 * i;
      B d = sq(z[j].a) + sq(z[j + 1].a);
      B cross = z[j].a * z[j + 5].a - z[j + 1].a * z[j + 4].a;
      B speed = cross / d;
      if (!i) {
        spin = minimum(spin, speed.lower());
        test(h * speed < B(3), "inner angle");
        inner = minimum(inner, sqrt(d).lower());
      } else {
        remote = minimum(remote, (speed * sign).lower());
        test(h * speed * sign < B(3) / 2, "outer angle");
        outer = minimum(
            outer, (sqrt(d) / eps - sqrt(sq(z[0].a) + sq(z[1].a)) / 2).lower());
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
  void derivative(array<B, N + 1> p, int k, int steps) {
    // U_s or U_ss on the closed slab, multiplied by one or two
    // powers of the positive step size. The highest coefficient is
    // evaluated on the tube, at a possibly different time.
    int d = (k == 0 || k == steps - 1) ? 2 : 1;
    B span = (B(1) / 2).extra(B(1) / 2), z;
    for (int j = N; j >= d; j--)
      z = z * span + p[j] * (d == 2 ? j * (j - 1) : j);
    if (k == 0) {
      initial = p[0];
      direction = z.positive() ? 1 : -1;
    }
    auto margin = z * (k == steps - 1 ? -direction : direction);
    if (d == 2)
      peak = minimum(peak, margin.lower());
    else
      slope = minimum(slope, margin.lower());
    test(margin.positive(), "potential monotonicity");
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
    B x = k ? z[2].a + z[0].a * e * k / 2 : z[0].a;
    B y = k ? z[3].a + z[1].a * e * k / 2 : z[1].a;
    result = result + (k ? e : B(1)) / sqrt(sq(x) + sq(y));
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
      res.bounds.derivative(a.pot, i, steps);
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
    return array<D, 4>{f(0) * cs + f(1) * sn, f(5) * cs - f(4) * sn,
                       f(3) * cs - f(2) * sn, f(6) * cs + f(7) * sn};
  };
  if (rigorous) {
    test((z[1].a * cs - z[0].a * sn).positive() &&
             (z[2].a * cs + z[3].a * sn).positive(),
         "side");
    res.bounds.finalv = potential(z, e);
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
  cout << "quarter 1 " << p << " " << n << " " << count << " " << power << " "
       << bits << " " << N << "\n";
  B pi, sn, cs;
  arb_const_pi(pi.a, bits);
  B angle = pi * n / (2 * m);
  arb_sin_cos(sn.a, cs.a, angle.a, bits);
  double r = double(n) / p;
  Four z{1, B::dbl(r), B::dbl(cbrt(2 * r * r / 3)), (pi / 2 + angle).mid()};
  for (int iter = 0; iter < 10; iter++) {
    auto run = evaluate(z, sn, cs, sign, count, false);
    auto C = inverse(run.jac);
    double change = 0;
    for (int i = 0; i < 4; i++) {
      auto err = product(C, run.val, i);
      change = max(change, abs(err.approx()));
      z[i] = (z[i] - err).mid();
    }
    if (change < 1e-32)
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
  emit("peak", b.peak);
  emit("slope", b.slope);
  auto [v, w, e, t] = domain;
  test(b.inner.positive() && b.outer.positive() && b.slope.positive() &&
           b.peak.positive(),
       "incomplete cover");
  B E = b.initial - (sq(v) / 2 + sq(w) * 2 / (sq(e) * 3));
  test(E.positive(), "energy");
  test(b.direction == 1 ? b.initial < b.finalv : b.finalv < b.initial,
       "potential orientation");
  auto left = E * 2 / b.initial - 1, right = E * 2 / b.finalv - 1;
  test((-(left * right)).positive(), "virial crossings");
  emit("sin", sn);
  emit("cos", cs);
  emit("binding", E);
  emit("U0", b.initial);
  emit("U1", b.finalv);
  emit("left", left);
  emit("right", right);
  emit("period", t * (4 * m) * E * sqrt(E) / sqrt(B(2)));
  cout << "success\n";
}
} // namespace
int main(int argc, char **argv) {
  try {
    test(argc == 5, "expected p n steps radius_bits");
    bits = 224;
    auto integer = [](const string &s) {
      size_t pos = 0;
      int v = stoi(s, &pos);
      test(s == to_string(v) && pos == s.size(), "bad integer");
      return v;
    };
    solve(integer(argv[1]), integer(argv[2]), integer(argv[3]),
          integer(argv[4]));
  } catch (const exception &e) {
    cerr << e.what() << "\n";
    return 2;
  }
}
