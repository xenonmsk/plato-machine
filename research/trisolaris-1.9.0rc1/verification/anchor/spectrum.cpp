// Fourier data on one reflected half-turn in the unit mean motion chart.
#include "../arb_euler/flow.hpp"
namespace {
constexpr int N = 24, modes = 6, steps = 96, exponent = 175;
using PowerArray = array<B, N + 1>;
using Jet = array<PowerArray, 8>;
struct C {
  B re, im;
};
B cube_root(B z) {
  test(z.positive(), "cube root");
  B t;
  arb_root_ui(t.a, z.a, 3, bits);
  return t;
}
B dyad() {
  string l, r;
  test(bool(cin >> l >> r), "missing dyadic endpoints");
  for (auto row : {l, r})
    test(row.size() <= 68 &&
             row.find_first_not_of("0123456789-") == string::npos,
         "bad endpoint");
  B z;
  arb_union(z.a, B::parse(l).a, B::parse(r).a, bits);
  return z * B::pow2(-exponent);
}
void emit(string label, B x) {
  test(arb_is_finite(x.a), "nonfinite output");
  cout << label << " " << x.dump() << "\n";
}
B product(const PowerArray &x, const PowerArray &y, int k) {
  B z;
  for (int j = 0; j <= k; j++)
    arb_addmul(z.a, x[j].a, y[k - j].a, bits);
  return z;
}
struct Gravity {
  PowerArray x, y, d, inv, root, w;
  Pair coefficient(B u, B v, int k) {
    x[k] = u;
    y[k] = v;
    d[k] = product(x, x, k) + product(y, y, k);
    if (!k) {
      test(d[0].positive(), "distance");
      inv[0] = 1 / d[0];
      root[0] = sqrt(inv[0]);
    } else {
      B x1, x2;
      for (int j = 1; j <= k; j++)
        arb_addmul(x1.a, d[j].a, inv[k - j].a, bits);
      for (int j = 1; j < k; j++)
        arb_addmul(x2.a, root[j].a, root[k - j].a, bits);
      inv[k] = -x1 / d[0];
      root[k] = (inv[k] - x2) / (root[0] * 2);
    }
    w[k] = product(root, inv, k);
    return {product(x, w, k), product(y, w, k)};
  }
};
struct Integrator {
  B a, b, m, e1, e2, g, l;
  Integrator(B x, B y, B z, B e)
      : a(x), b(y), m(a + b), e1(e * a / m), e2(e * b / m), g(z * sq(e) / m),
        l(-(m + z) * sq(e) * e / sq(m)) {}
  Jet eval(const State &z, B dt, int n) const {
    Jet u;
    for (int i = 0; i < 8; i++)
      u[i][0] = z[i];
    array<Gravity, 3> f;
    for (int j = 0; j < n; j++) {
      auto A = f[0].coefficient(u[0][j], u[1][j], j);
      auto L =
          f[1].coefficient(u[2][j] - u[0][j] * e1, u[3][j] - u[1][j] * e1, j);
      auto R =
          f[2].coefficient(u[2][j] + u[0][j] * e2, u[3][j] + u[1][j] * e2, j);
      for (int i = 0; i < 4; i++)
        u[i][j + 1] = u[i + 4][j] * dt / (j + 1);
      for (int i = 0; i < 2; i++) {
        u[i + 4][j + 1] = (g * (L[i] - R[i]) - A[i]) * dt / (j + 1);
        u[i + 6][j + 1] = l * (b * L[i] + a * R[i]) * dt / (j + 1);
      }
    }
    return u;
  }
  Jet step(State &z, B dt) const {
    State enc = z;
    B span = (dt / 2).extra(dt / 2);
    for (int j = 0; j < 24; j++) {
      auto derivative = eval(enc, 1, 1);
      bool done = true;
      for (int i = 0; i < 8; i++) {
        auto guess = z[i] + derivative[i][1] * span;
        if (!guess.inside(enc[i])) {
          done = false;
          arb_union(enc[i].a, guess.a, z[i].a, bits);
          enc[i] = enc[i].extra(guess.rad() / 4 + B::pow2(-190));
        }
      }
      if (done) {
        Jet jet = eval(z, dt, N - 1);
        Jet tail = eval(enc, dt, N);
        for (int i = 0; i < 8; i++) {
          jet[i][N] = tail[i][N];
          z[i] = 0;
          for (auto &v : jet[i])
            z[i] = z[i] + v;
        }
        return jet;
      }
    }
    throw runtime_error("Picard inclusion");
  }
};
struct Harmonic {
  B advance;
  array<C, N> weights;
  B total;
  void prepare(B phase) {
    advance = phase;
    PowerArray coeff;
    coeff[0] = 1;
    for (int i = 1; i <= N; i++)
      coeff[i] = coeff[i - 1] * phase / i;
    for (int j = 0; j < N; j++) {
      B u, v;
      for (int i = 0; i < N; i++) {
        B t = coeff[i] / (i + j + 1);
        if (i % 4 >= 2)
          t = -t;
        if (i % 2)
          v = v + t;
        else
          u = u + t;
      }
      B error = coeff[N].upperabs() / (N + j + 1);
      weights[j] = {u.extra(error), v.extra(error)};
    }
  }
  void add(int k, const PowerArray &x, const PowerArray &y) {
    B sn, cs;
    arb_sin_cos(sn.a, cs.a, (advance * k).a, bits);
    B u, v;
    for (int j = 0; j < N; j++) {
      auto [c, s] = weights[j];
      u = u + c * x[j] + s * y[j];
      v = v + c * y[j] - s * x[j];
    }
    total =
        total +
        (u * cs + v * sn).extra((x[N].upperabs() + y[N].upperabs()) / (N + 1));
  }
};
struct Moments {
  array<Harmonic, 2 * modes + 1> harmonic;
  B omega, scale, unit, energy;
  Moments(B freq, B sc, B h, B pi) : omega(freq), scale(sc), unit(h / pi) {
    for (int k = -modes; k <= modes; k++)
      harmonic[k + modes].prepare((omega * h + pi * k) / steps);
  }
  void observe(int step, const Jet &u, int base) {
    auto &x = u[base], &y = u[base + 1];
    for (auto &f : harmonic)
      f.add(step, x, y);
    PowerArray a, b;
    for (int j = 0; j <= N; j++) {
      a[j] = u[4 + base][j] + omega * y[j];
      b[j] = u[5 + base][j] - omega * x[j];
    }
    // Each entry of degree N is a time-dependent interval coefficient
    // covering all remainder positions. Integrating termwise is inclusion
    // preserving.
    for (int j = 0; j <= N; j++)
      for (int k = 0; k <= j; k++) {
        B v = k == j ? sq(a[j]) + sq(b[j]) : (a[j] * a[k] + b[j] * b[k]) * 2;
        energy = energy + v / (1 + j + k);
      }
  }
  void write(string key) const {
    emit(key + "d", energy * sq(scale * unit) / steps);
    for (int j = -modes; j <= modes; j++)
      emit(key + to_string(j), harmonic[j + modes].total * scale / steps);
  }
};
void solve(int a, int b, int cv, int pv, int n, bool cell) {
  B c = cell ? dyad() : B(cv), p = cell ? dyad() : B(pv);
  test(a > 0 && a <= 10000 && b > 0 && b <= 10000 && c.positive() &&
           c < B(10001) && B(7) < p && p < B(100001) && n != 0 && n >= -10000 &&
           n <= 10000 && B(7 * abs(n)) < p,
       "profile");
  B v = dyad(), w = dyad(), e = dyad(), h = dyad(), pi;
  test(v.positive() && (w * n).positive() && e.positive() && h.positive(),
       "initial state");
  arb_const_pi(pi.a, bits);
  B omega = pi * p / ((p - n) * h), sc = cube_root(sq(omega));
  B ep = cube_root(B(a + b) / (a + b + c) / p / p * sq(B(n)));
  Moments x(omega, sc, h, pi), y(omega * n / p, sc * ep / e, h, pi);
  Integrator integrate(a, b, c, e);
  State z{1, 0, 1, 0, 0, v, 0, w};
  for (int k = 0; k < steps; k++) {
    auto jet = integrate.step(z, h / steps);
    x.observe(k, jet, 0);
    y.observe(k, jet, 2);
  }
  B sn, cs;
  arb_sin_cos(sn.a, cs.a, (pi * n / (p - n)).a, bits);
  for (int l : {0, 2}) {
    test((z[l] * sn - z[l + 1] * cs).has_zero() &&
             (z[4 + l] * cs + z[5 + l] * sn).has_zero(),
         "alignment");
    test(((z[l] * cs + z[l + 1] * sn) * (l ? 1 : -1)).positive(),
         "orientation");
  }
  cout << (cell ? "local 1 " : "anchor 1 ") << a << " " << b << " " << cv << " "
       << pv << " " << n << " " << steps << " " << N << " " << modes << " "
       << bits << "\n";
  x.write("x");
  y.write("y");
  cout << "complete\n";
}
} // namespace
int main(int argc, char **argv) {
  try {
    test(argc == 6 || (argc == 7 && string(argv[6]) == "local"), "arguments");
    bits = 224;
    auto integer = [](const string &value) {
      int num = stoi(value);
      test(to_string(num) == value, "bad integer");
      return num;
    };
    solve(integer(argv[1]), integer(argv[2]), integer(argv[3]),
          integer(argv[4]), integer(argv[5]), argc == 7);
  } catch (const exception &e) {
    cerr << e.what() << "\n";
    return 2;
  }
}
