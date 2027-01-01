// Fixed-point shooting for two unit masses and an outer mass m.
// Unknowns are the initial inner speed v, the length parameter q and the
// duration h.
#include "../annulus_check/fixed.hpp"
namespace {
template <int jets, int N> struct Flight {
  using T = V<jets>;
  using Kernel = Flow<jets, N>;
  using State = typename Kernel::State;
  typename Kernel::Pair inner, plus, minus;
  array<State, N + 1> c;
  T v, q, m, e, lambda, sigma, L;
  I clear = 2 * S, spin = 2 * S, outer = 2 * S, rates = 2 * S;

  Flight(B vi, B qi, B mi) : v(vi, 1), q(qi, 2), m(mi, 3) {
    auto h = (T(2) + m).inv();
    e = m * m * q * B(8) * h;
    lambda = q * m * e * B(2);
    sigma = lambda * m * e * B(2);
    L = m * e * e / 2;
  }

  void expand(const State &z, B dt, int degree) {
    c[0] = z;
    for (int k = 0; k < degree; ++k) {
      auto &a = c[k], &t = c[k + 1];
      T x = a[0], y = a[1], A = T(k == 0) + sigma * a[2], Y = lambda * a[3];
      auto f = inner.term(x, y, k);
      auto fp = plus.term(A + e * x / 2, T(0) - Y + e * y / 2, k);
      auto fm = minus.term(A - e * x / 2, T(0) - Y - e * y / 2, k);
      for (int j = 0; j < 4; ++j)
        t[j] = a[j + 4] * dt / (k + 1);
      for (int j = 0; j < 2; ++j)
        t[j + 4] = (L * (fm[j] - fp[j]) - f[j]) * dt / (k + 1);
      t[6] = (T(0) - fp[0] - fm[0]) * dt / (2 * (k + 1));
      t[7] = m * e * (fp[1] + fm[1]) * dt / (k + 1);
    }
  }

  State tube(const State &z, B dt) {
    State t = z;
    B span(min(I(0), dt.l), max(I(0), dt.r));
    for (int it = 0; it < 28; ++it) {
      expand(t, 1, 1);
      bool ok = true;
      for (int j = 0; j < 8; ++j)
        for (int k = 0; k < jets; ++k) {
          B b = z[j].b[k] + c[1][j].b[k] * span;
          B &u = t[j].b[k];
          if (!b.inside(u)) {
            ok = false;
            I pad = (b.r - b.l) / 4 + 256;
            u = B(min(b.l, u.l) - pad, max(b.r, u.r) + pad);
          }
        }
      if (ok)
        return t;
    }
    throw std::runtime_error("no a priori enclosure");
  }

  void guard(const State &z, B time) {
    B x = z[0].val(), y = z[1].val(), U = z[2].val(), V = z[3].val();
    B A = B(1) + sigma.val() * U, W = lambda.val() * V;
    B d0 = sq(x) + sq(y), d1 = sq(A) + sq(W);
    B a = x * z[5].val() - y * z[4].val();
    B b = A * z[7].val() - V * sigma.val() * z[6].val();
    clear = min(clear, min(d0.l, (d1 - sq(e.val()) * d0 / 4).l));
    spin = min(spin, a.l);
    outer = min(outer, b.l);
    rates = min(
        rates, min((d0 * B(3) - a * time).l, (d1 - b * lambda.val() * time).l));
    check(clear > 0 && spin > 0 && outer > 0 && rates > 0, "geometric margin");
  }

  // Outputs are three residuals and the scaled observable tan(-phi)/m^3.
  // The time derivative uses the endpoint vector field and a fresh jet.
  array<T, 4> terminal(const State &z) {
    T A = T(1) + sigma * z[2], Q = z[3] * A.inv(), t = lambda * Q;
    return {z[0] - z[1] * t, z[5] + z[4] * z[0] * z[1].inv(),
            z[6] + q * Q * z[7], q * q * B(16) * (T(2) + m).inv() * Q};
  }

  void evaluate(B h, int cuts) {
    B duration((h.l + h.r) / 2, (h.l + h.r) / 2), delta = h - duration;
    B dt = duration / cuts;
    State z{1, 0, 0, 0, 0, v, 0, v};
    for (int i = 0; i < cuts; ++i) {
      auto t = tube(z, dt);
      guard(t, h);
      expand(t, dt, N);
      auto tail = c[N];
      expand(z, dt, N - 1);
      z = tail;
      for (int k = N - 1; k >= 0; --k)
        for (int j = 0; j < 8; ++j)
          z[j] = z[j] + c[k][j];
    }
    auto t = tube(z, delta);
    guard(t, h);
    check((B(1) + sigma.val() * t[2].val()).l > 0 && t[1].val().l > 0,
          "terminal orientation");
    auto f = terminal(t);
    for (auto &y : f)
      write(y.val());
    if constexpr (jets > 1) {
      expand(t, B(1), 1);
      for (int j = 0; j < 8; ++j)
        t[j].b[1] = c[1][j].val();
      auto partial = terminal(t);
      for (int j = 0; j < 4; ++j) {
        write(f[j].b[1]);
        write(f[j].b[2]);
        write(partial[j].b[1]);
        write(f[j].b[3]);
      }
    }
    for (auto x : {clear, spin, outer, rates})
      write(B(x, x));
  }
};
template <int N> void run(int jets, int cuts) {
  B v = read(), q = read(), h = read(), m = read();
  check(q.l > 0 && v.l > 0 && h.l > 0, "launch");
  if (jets == 1)
    Flight<1, N>(v, q, m).evaluate(h, cuts);
  else
    Flight<4, N>(v, q, m).evaluate(h, cuts);
}
} // namespace
int main() {
  try {
    int N, cuts, jets;
    check(bool(std::cin >> N >> cuts >> jets), "header");
    check((jets == 1 || jets == 4) && cuts >= 16 && cuts <= 256, "settings");
    std::cout << "return 1 202 " << N << " " << cuts << " " << jets << "\n";
    if (N == 12)
      run<12>(jets, cuts);
    else if (N == 23)
      run<23>(jets, cuts);
    else
      throw std::runtime_error("degree");
    std::string s;
    check(!(std::cin >> s), "extra input");
    std::cout << "complete\n";
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 2;
  }
}
