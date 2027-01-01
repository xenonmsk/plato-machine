// Fixed-time cubic propagation for the Euler and reduced brake charts.
// The weighted worker uses two relative vectors with a different mass law.
#include "../arb_euler/flow.hpp"
namespace {
bool trace = false;
using Jet = array<B, 4>;
using Curve = array<Jet, 8>;
using DoubleSeries = array<Poly, 4>;
B input() {
  string v;
  cin >> v;
  test(!v.empty() && v.size() <= 500 &&
           v.find_first_not_of("-0123456789") == string::npos,
       "bad integer");
  fmpz_t n;
  fmpz_init(n);
  int err = fmpz_set_str(n, v.c_str(), 10);
  B x;
  arb_set_fmpz(x.a, n);
  fmpz_clear(n);
  test(!err, "bad integer");
  return x;
}
B read_box(const B &scale) {
  B a = input(), b = input(), t;
  test(!arb_gt(a.a, b.a), "reversed bounds");
  arb_union(t.a, a.a, b.a, bits);
  return t / scale;
}
B separation(const B &a, const B &b, int l) {
#ifdef TRISOLARIS_WEIGHTED
  return l == 0 ? a : l == 1 ? b : a - b;
#else
  if (l == 0)
    return a - b;
  return l == 1 ? a * 2 + b : a + b * 2;
#endif
}
B product(const DoubleSeries &x, const DoubleSeries &y, int n, int k,
          int start = 0) {
  B out;
  for (int p = 0; p <= n; p++)
    arb_dot(out.a, out.a, 0, x[p].c + start, 1, y[n - p].c + k - start, -1,
            k + 1 - start, bits);
  return out;
}
struct Difference {
  DoubleSeries x, y, d, weighted, w;
  B inv;
  void eval(int k, const array<DoubleSeries, 4> &q, int axis,
            array<Jet, 2> &f) {
    for (int i = 0; i < 4; i++) {
      x[i].put(k, separation(q[0][i].get(k), q[2][i].get(k), axis));
      y[i].put(k, separation(q[1][i].get(k), q[3][i].get(k), axis));
    }
    for (int n = 0; n <= 3; n++) {
      auto den = product(x, x, n, k) + product(y, y, n, k);
      d[n].put(k, den);
      weighted[n].put(k, den * k);
      if (k == 0 && n == 0) {
        inv = 1 / den;
        w[0].put(0, inv / sqrt(den));
      } else if (k == 0) {
        B s;
        for (int j = 1; j <= n; j++)
          s = s + d[j].get(0) * w[n - j].get(0) * (2 * n + j);
        w[n].put(0, -s * inv / (2 * n));
      } else {
        B s = product(d, w, n, k, 1) + product(weighted, w, n, k, 1) / (2 * k);
        for (int j = 1; j <= n; j++)
          s = s + d[j].get(0) * w[n - j].get(k);
        w[n].put(k, -s * inv);
      }
      f[0][n] = product(w, x, n, k);
      f[1][n] = product(w, y, n, k);
    }
  }
};
struct Expansion {
  array<DoubleSeries, 4> q;
  Difference pairs[3];
  void series(const Curve &s, const B &h, int top, Curve &out, bool last) {
    if (!last)
      out = s;
    for (int i = 0; i < 4; i++)
      for (int j = 0; j < 4; j++) {
        q[i][j].put(0, s[i][j]);
        q[i][j].put(1, s[i + 4][j] * h);
      }
    for (int k = 0; k < top; k++) {
      array<Jet, 2> f[3];
      for (int a = 0; a < 3; a++)
        pairs[a].eval(k, q, a, f[a]);
      for (int i = 0; i < 4; i++)
        for (int n = 0; n < 4; n++) {
          int b = i % 2;
#ifdef TRISOLARIS_WEIGHTED
          const auto &[u, v2, w] = masses;
          B a = i < 2 ? -(u + w) * f[0][b][n] - v2 * (f[1][b][n] + f[2][b][n])
                      : -(v2 + w) * f[1][b][n] - u * (f[0][b][n] - f[2][b][n]);
#else
          B a = i < 2 ? -f[0][b][n] - f[1][b][n] : f[0][b][n] - f[2][b][n];
#endif
          B v = a * h / (k + 1);
          q[i][n].put(k + 2, v * h / (k + 2));
          if (!last) {
            out[i][n] = out[i][n] + q[i][n].get(k + 1);
            out[i + 4][n] = out[i + 4][n] + v;
          } else if (k + 1 == top) {
            out[i][n] = q[i][n].get(top);
            out[i + 4][n] = v;
          }
        }
    }
  }

  void advance(Curve &s, const B &h, B &clear) {
    Curve tube = s, image, point, tails;
    const B one = 1, span = (h / 2).extra(h / 2);
    bool ok = false;
    for (int it = 0; it < 22; it++) {
      series(tube, one, 1, image, true);
      ok = true;
      for (int i = 0; i < 8; i++)
        for (int j = 0; j < 4; j++) {
          auto guess = s[i][j] + span * image[i][j];
          if (!guess.inside(tube[i][j])) {
            ok = false;
            auto pad = (guess.rad() + s[i][j].rad()) / 3 + B::pow2(6 - bits);
            arb_union(tube[i][j].a, s[i][j].a, guess.a, bits);
            tube[i][j] = tube[i][j].extra(pad);
          }
        }
      if (ok)
        break;
    }
    test(ok, "unresolved Picard enclosure");
    for (int i = 0; i < 3; i++) {
      auto dist = sq(separation(tube[0][0], tube[2][0], i)) +
                  sq(separation(tube[1][0], tube[3][0], i));
      test(dist.positive(), "unresolved pair distance");
      clear = minimum(clear, dist.lower());
    }
    if (trace) {
      cerr << h.dump() << "\n";
      for (const auto &v : tube)
        for (const B &x : v)
          cerr << x.dump() << "\n";
    }
    series(s, h, degree - 1, point, false);
    series(tube, h, degree, tails, true);
    for (int i = 0; i < 8; i++)
      for (int j = 0; j < 4; j++) {
        if (trace)
          cerr << tails[i][j].dump() << "\n";
        s[i][j] = point[i][j].extra(tails[i][j].upperabs());
        if (trace)
          cerr << s[i][j].dump() << "\n";
        test(arb_is_finite(s[i][j].a), "nonfinite propagation");
      }
  }
};
double propose(const Curve &s) {
  double dt = 1.e4;
  for (int k = 0; k < 3; k++) {
    auto at = [&](int i) {
      return separation(s[i][0], s[i + 2][0], k).approx();
    };
    auto d = hypot(at(0), at(1)), v = hypot(at(4), at(5));
    dt = min(dt, d * std::sqrt(d));
    if (v > 0)
      dt = min(dt, d / v);
  }
  return fraction * dt;
}
} // namespace
int main(int argc, char **argv) {
  try {
    trace = argc == 2 && string(argv[1]) == "--trace";
    test(trace || argc == 1, "usage: transport [--trace]");
    cin >> bits >> degree >> fraction;
    test(bits >= 150 && bits <= 1024 && degree >= 24 && degree <= 180 &&
             fraction >= 0.002 && fraction <= .12,
         "profile");
    B denominator = input();
    test(denominator.positive(), "scale");
#ifdef TRISOLARIS_WEIGHTED
    Triple m;
    for (B &mass : m) mass = read_box(denominator);
    set_masses(m[0],m[1],m[2]);
#endif
    B left = read_box(denominator);
    test(left.positive(), "duration");
    Curve state;
    for (int n = 0; n < 4; n++)
      for (int i = 0; i < 8; i++)
        state[i][n] = read_box(denominator);
    B clear(1);
    Expansion system;
    for (int j = 1; j <= 100000; j++) {
      double h = propose(state);
      test(isfinite(h) && h > 1.e-16, "step too small");
      bool last = left.approx() <= h * 1.04;
      B step = last ? left : B::dbl(h);
      test(step.positive(), "time ordering");
      system.advance(state, step, clear);
      if (last) {
        cout << j << "\n" << sqrt(clear).lower().dump() << "\n";
        for (int n = 0; n < 4; n++)
          for (int i = 0; i < 8; i++)
            cout << state[i][n].dump() << "\n";
        return 0;
      }
      left = left - step;
    }
    throw runtime_error("step limit");
  } catch (const exception &e) {
    cerr << e.what() << "\n";
    return 2;
  }
}
