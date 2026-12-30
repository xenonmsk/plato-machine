// A parameter slab including r=0. Do not divide an interval by r.
#include "jacobi.hpp"
namespace {
struct Problem {
  B r, d, halfPi, angle, sn, cs, sinc, offset;
  Four rad;
  int steps;
  Problem(int order, int cuts) : steps(cuts) {
    test(order >= 8 && order <= 22 && steps >= 24 && steps <= 128, "profile");
    B pi;
    arb_const_pi(pi.a, bits);
    halfPi = pi / 2;
    r = B(0).extra(B::pow2(-order));
    d = B(0).extra(B(order == 8 ? 23 : order == 9 ? 15 : 9) / 1024);
    // symmetric d is harmless, the physical curve uses only d >= 0.
    B f = halfPi / (1 - r);
    angle = f * r;
    sn = B(0).extra(angle.upperabs());
    cs = B(1).extra(sq(angle).upperabs() / 2);
    sinc = f * B(1).extra(sq(angle).upperabs() / 6);
    rad = {B::pow2(-13), B::pow2(-5), B::pow2(-5), B::pow2(-11)};
    offset = angle.upperabs() + rad[3];
  }

  B large = B(0), clear = B(2), low = B(2), high = B(2), speed = B(2),
    rate = B(2);
  void geometry(const Vec &z, B epsilon) {
    B x = z[0].a, y = z[1].a, s = z[2].a, t = z[3].a;
    B xx = sq(x) + sq(y), yy = sq(s) + sq(r * t);
    B xi = (x * z[5].a - y * z[4].a) / xx;
    B eta = (s * z[7].a - sq(r) * t * z[6].a) / yy;
    clear = minimum(
        clear, minimum(sqrt(xx), sqrt(yy) - epsilon.upperabs() * sqrt(xx) / 2)
                   .lower());
    large = maximum(
        large, maximum(sqrt(xx), sqrt(yy) + epsilon.upperabs() * sqrt(xx) / 2)
                   .upperabs());
    low = minimum(low, xi.lower());
    high = minimum(high, eta.lower());
    speed = minimum(speed, (xi - r * eta).lower());
    B h = halfPi + offset;
    rate = minimum(rate, minimum(3 - h * xi, B(3) / 2 - h * r.upperabs() * eta).lower());
  }
  Four end(bool whole, Matrix &derivative) {
    B v = 1, W = 1, M = 1;
    if (whole) {
      v = v.extra(rad[0]);
      W = W.extra(rad[1]);
      M = M.extra(rad[2]);
    }
    Vec state{1, 0, 1, 0, 0, D(v, 0), 0, D(W, 1)};
    JetEngine<true> flow(r, d, M);
    B h = halfPi / steps;
    for (int k = 0; k < steps; k++) {
      auto tube = flow.tube(state, h);
      geometry(tube, flow.e.a);
      flow.eval(tube, h, N, false);
      Vec tails;
      for (int i = 0; i < 8; i++)
        tails[i] = flow.u[i][N];
      flow.eval(state, h, N - 1, false);
      for (int i = 0; i < 8; i++) {
        D x;
        for (int j = 0; j < N; j++)
          x = x + flow.u[i][j];
        for (int j = 0; j < 4; j++)
          x.at(j) = x.at(j).extra(tails[i].at(j).upperabs());
        state[i] = x;
      }
    }
    auto ext = flow.tube(state, offset, true);
    geometry(ext, flow.e.a);
    flow.eval(ext, 1, 1, false);
    auto residual = [&](auto f) {
      return array<D, 4>{f(0) * cs + f(1) * sn, f(5) * cs - f(4) * sn,
                         f(3) * cs - f(2) * sinc, f(6) * cs + f(7) * sinc};
    };
    auto value = residual([&](int i) { return ext[i]; });
    auto tau = residual([&](int i) { return flow.u[i][1]; });
    for (int i = 0; i < 4; i++) {
      for (int j = 0; j < 3; j++)
        derivative.set(i, j, value[i].g[j]);
      derivative.set(i, 3, tau[i].a);
    }
    test((ext[1].a * cs - ext[0].a * sn).positive() &&
             (ext[2].a * cs + r * ext[3].a * sn).positive(),
         "orientation");
    // Centre only: advance time and final angle together by phi.
    Four val{state[0].a + angle * (tau[0].a + ext[1].a * cs - ext[0].a * sn),
             state[5].a + angle * (tau[1].a - ext[4].a * cs - ext[5].a * sn),
             value[2].a, value[3].a};
    return val;
  }
  void solve() {
    Matrix D0(4), J(4);
    auto v = end(false, D0);
    end(true, J);
    auto C = inverse(D0);
    auto M = C * J;
    B worst;
    for (int i = 0; i < 4; i++) {
      B q = product(C, v, i).upperabs();
      emit("f" + to_string(i), v[i]);
      emit("r" + to_string(i), rad[i]);
      for (int j = 0; j < 4; j++) {
        q = q + (M.get(i, j) - int(i == j)).upperabs() * rad[j];
        emit("C" + to_string(i) + to_string(j), C.get(i, j));
        emit("J" + to_string(i) + to_string(j), J.get(i, j));
      }
      q = q / rad[i];
      worst = maximum(worst, q);
      emit("q" + to_string(i), q);
      if (!(q < B(1)))
        cerr << "unresolved row " << i << " ratio " << q.show(9) << "\n";
    }
    emit("large", large);
    emit("clear", clear);
    emit("inner", low);
    emit("outer", high);
    emit("relative", speed);
    emit("lift", rate);
    test(worst < B(1) && clear.positive() && low.positive() &&
             high.positive() && speed.positive() && rate.positive(),
         "inconclusive");
    cout << "success\n";
  }
};
} // namespace
int main(int argc, char **argv) {
  try {
    test(argc == 3, "expected exponent and steps");
    bits = 192;
    int k = stoi(argv[1]), n = stoi(argv[2]);
    cout << "slab 1 " << k << " " << n << "\n";
    Problem(k, n).solve();
  } catch (const exception &e) {
    cerr << e.what() << "\n";
    return 2;
  }
}
