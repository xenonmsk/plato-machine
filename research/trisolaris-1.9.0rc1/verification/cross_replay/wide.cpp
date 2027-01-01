#include "recurrence.hpp"
namespace {
B read_fraction() {
  string n, d;
  test(bool(cin >> n >> d), "incomplete rational");
  B x = B::parse(n), y = B::parse(d);
  test(y.positive(), "denominator");
  return x / y;
}
B read_range() {
  B m = read_fraction(), r = read_fraction();
  test(r.positive() || arb_is_zero(r.a), "negative radius");
  return m.extra(r);
}
template <int K, int N> void wide(int a, int b, int sign, int steps) {
  using T = Jet<K>;
  B q = read_range(), c = read_range(), v = read_range(), w = read_range(),
    e = read_range(), h = read_range();
  test(B(100) < q && c.positive() && v.positive() && (w * sign).positive() &&
           e.positive() && h.positive(),
       "domain");
  T V(v, 0), W(w, 1), E(e, 2), C(c, 3);
  auto I = E.inv();
  typename EdgeFlight<K, N, true>::V z{1, 0, I, 0, 0, V, 0, W * I, V * V - T(1),
                                       0};
  EdgeFlight<K, N, true> ode(a, b, C, h.mid() / steps);
  B clear = 100, lift = 100;
  for (int i = 0; i <= steps; i++) {
    if (i == steps)
      ode.step = h.rad();
    auto enc = ode.tube(z, i == steps);
    auto f = [&](int j) { return enc[j].x; };
    B X = sq(f(0)) + sq(f(1)), Y = sq(f(2)) + sq(f(3));
    B u = h * (f(0) * f(5) - f(1) * f(4)) / X;
    B t = sign * h * (f(2) * f(7) - f(3) * f(6)) / Y;
    clear = minimum(clear, minimum(X, Y - X).lower());
    lift = minimum(
        lift, minimum(minimum(u, B(6) - u), minimum(t, B(3) / 2 - t)).lower());
    z = (i == steps) ? enc : ode.advance(z, enc);
  }
  B pi, cs, sn;
  arb_const_pi(pi.a, bits);
  B phi = pi * sign / (q - sign);
  arb_sin_cos(sn.a, cs.a, phi.a, bits);
  B side =
      minimum(-(z[0].x * cs + z[1].x * sn), z[2].x * cs + z[3].x * sn).lower();
  test(clear.positive() && lift.positive() && side.positive(), "geometry");
  auto f = [&](auto get) {
    return array<T, 4>{get(1) * cs - get(0) * sn, get(9) * cs - get(8) * sn,
                       get(3) * cs - get(2) * sn, get(6) * cs + get(7) * sn};
  };
  auto res = f([&](int i) { return z[i]; });
  cout << "wide 1 " << a << " " << b << " " << sign << " " << steps << " " << N
       << " " << K << "\n";
  emit("clear", clear);
  emit("lift", lift);
  emit("side", side);
  for (int i = 0; i < 4; i++)
    emit("f" + to_string(i), res[i].x);
  if constexpr (K > 0) {
    ode.eval(z, 1, 1);
    auto time = f([&](int i) { return ode.series[i][1]; });
    B phiQ = -pi * sign / sq(q - sign);
    for (int i = 0; i < 4; i++) {
      for (int j = 0; j < 4; j++)
        emit("J" + to_string(i) + to_string(j), res[i].d[j]);
      emit("h" + to_string(i), time[i].x);
      int t = array<int, 4>{0, 8, 2, 6}[i];
      B D =
          i == 3 ? z[7].x * cs - z[6].x * sn : -(z[t].x * cs + z[t + 1].x * sn);
      emit("q" + to_string(i), D * phiQ);
    }
  }
  cout << "success\n";
}
} // namespace
int main() {
  try {
    bits = 160;
    int a, b, s, k;
    test(bool(cin >> a >> b >> s >> k), "header");
    test(a >= 1 && a <= 3 && b >= 1 && b < a && (s == 1 || s == -1),
         "parameters");
    if (k == 0)
      wide<0, 20>(a, b, s, 42);
    else if (k == 1)
      wide<4, 15>(a, b, s, 48);
    else
      throw runtime_error("unknown mode");
  } catch (exception &e) {
    cerr << e.what() << "\n";
    return 2;
  }
}
