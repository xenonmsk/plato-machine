#include "recurrence.hpp"
namespace {
B dyadic() {
  string number;
  test(bool(cin >> number), "missing input");
  B x = B::parse(number);
  test(arb_is_exact(x.a), "nonexact centre");
  return x * B::pow2(-202);
}
template <int K, int N>
void solve(int a, int b, int sign, int steps, int P, int C, int Q) {
  using T = Jet<K>;
  B delta = K ? B::pow2(-P) : B(0);
  B q = dyadic().extra(K ? B::pow2(-Q) : B(0)),
    mass = dyadic().extra(K ? B::pow2(-C) : B(0));
  T v(dyadic().extra(delta), 0), w(dyadic().extra(delta), 1),
      e(dyadic().extra(delta), 2), c(mass, 3);
  B h = dyadic().extra(delta);
  test(B(100) < q && mass.positive() && h.positive() && v.x.positive() &&
           (w.x * sign).positive(),
       "domain");
  T one = e.inv();
  B Bm = B(b) / (a + b);
  // R=q2-q1, S=q3-q1 in units where |R(0)|=1.
  typename EdgeFlight<K, N>::V z{1, 0, one + T(Bm), 0,
                                 0, v, 0,           w * one + v * Bm};
  EdgeFlight<K, N> ode(a, b, c, h / steps);
  B clear(1000), lift(1000);
  for (int j = 0; j < steps; j++) {
    auto enc = ode.tube(z);
    auto get = [&](int k) { return enc[k].x; };
    B x = get(0), y = get(1), X = get(2) - Bm * x, Y = get(3) - Bm * y;
    B Ri = sq(x) + sq(y), Ro = sq(X) + sq(Y);
    B si = h * (x * get(5) - y * get(4)) / Ri;
    B so = h * sign *
           (X * (get(7) - Bm * get(5)) - Y * (get(6) - Bm * get(4))) / Ro;
    clear = minimum(clear, minimum(Ri, Ro - Ri).lower());
    lift = minimum(
        lift,
        minimum(minimum(si, so), minimum(B(6) - si, B(3) / 2 - so)).lower());
    z = ode.advance(z, enc);
  }
  B pi, cs, sn;
  arb_const_pi(pi.a, bits);
  B phi = pi * sign / (q - sign);
  arb_sin_cos(sn.a, cs.a, phi.a, bits);
  B side = minimum(-(z[0].x * cs + z[1].x * sn),
                   (z[2].x - Bm * z[0].x) * cs + (z[3].x - Bm * z[1].x) * sn)
               .lower();
  test(clear.positive() && lift.positive() && side.positive(),
       "invalid geometry");
  auto f = [&](auto get) {
    return array<T, 4>{get(1) * cs - get(0) * sn, get(4) * cs + get(5) * sn,
                       get(3) * cs - get(2) * sn, get(6) * cs + get(7) * sn};
  };
  auto res = f([&](int i) { return z[i]; });
  cout << "edges 1 " << a << " " << b << " " << sign << " " << steps << " " << N
       << " " << K << " " << P << " " << C << " " << Q << "\n";
  emit("clear", clear);
  emit("lift", lift);
  emit("side", side);
  for (int i = 0; i < 4; i++)
    emit("f" + to_string(i), res[i].x);
  if constexpr (K != 0) {
    emit("action", ode.action);
    ode.eval(z, 1, 1);
    auto time = f([&](int i) { return ode.series[i][1]; });
    B phiQ = -pi * sign / sq(q - sign);
    for (int i = 0; i < 4; i++) {
      for (int j = 0; j < 4; j++)
        emit("J" + to_string(i) + to_string(j), res[i].d[j]);
      emit("h" + to_string(i), time[i].x);
      int t = i % 2 ? 4 : 0;
      t += (i >= 2 ? 2 : 0);
      B D = i % 2 ? z[t + 1].x * cs - z[t].x * sn
                  : -(z[t].x * cs + z[t + 1].x * sn);
      emit("q" + to_string(i), D * phiQ);
    }
  }
  cout << "success\n";
}
} // namespace
int main() {
  try {
    bits = 320;
    int a, b, s, p, c, q, mode;
    test(bool(cin >> a >> b >> s >> p >> c >> q >> mode), "header");
    test(a >= 1 && a <= 3 && b >= 1 && b < a && (s == 1 || s == -1) &&
             p >= 50 && p <= 140 && c >= 50 && c <= 140 && q >= 50 && q <= 140,
         "range");
    if (mode == 0)
      solve<0, 54>(a, b, s, 104, p, c, q);
    else if (mode == 1)
      solve<4, 23>(a, b, s, 76, p, c, q);
    else
      throw runtime_error("invalid profile");
  } catch (exception &e) {
    cerr << e.what() << "\n";
    return 2;
  }
}
