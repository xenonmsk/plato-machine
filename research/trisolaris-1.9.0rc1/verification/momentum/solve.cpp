// A parameter slab including r=0. Do not divide an interval by r.
#include "sensitivity.hpp"
namespace {
struct Problem {
  B r, d, halfPi, angle, sn, cs, sinc, offset;
  Four rad;
  int steps;
  B alpha, base, mid, sn0, cs0, width;
  explicit Problem(int part) : steps(68) {
    test(part >= 0 && part < 4, "cell");
    B pi;
    arb_const_pi(pi.a, bits);
    halfPi = pi / 2;
    mid = B(2 * part - 7) / 8 / 48;
    r = mid.extra(B(1) / 8 / 48);
    alpha = (B(1) / 8).extra(B(1) / 8);
    B top;
    arb_root_ui(top.a, sq(r.upperabs()).a, 3, bits);
    d = (top / 2).extra(top / 2);
    base = halfPi / (1 - mid);
    angle = halfPi * r / (1 - r);
    B phi = base * mid;
    width = (angle - phi).upperabs();
    arb_sin_cos(sn0.a, cs0.a, phi.a, bits);
    sn = sn0.extra(width);
    cs = cs0.extra(width * angle.upperabs());
    sinc = halfPi / (1 - r) * B(1).extra(sq(angle).upperabs() / 6);
    rad = {B(214) / 65536, B(1830) / 65536, B(3280) / 65536, B(350) / 65536};
    offset = width + rad[3];
  }
  void solve() {
    B v = B(1).extra(rad[0]), W = B(1).extra(rad[1]), M = B(1).extra(rad[2]);
    Vec state{1, 0, 1, 0, 0, D(v), 0, D(W)};
    Sensitivity flow(r, d, M, alpha);
    B h = base / steps;
    for (int k = 0; k < steps; k++) {
      auto tube = flow.tube(state, h);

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

    D snj(sn), csj(cs), lj(sinc);
    B phiDot = 3 * angle / (1 - r);
    snj.g[0] = cs * phiDot;
    csj.g[0] = -sn * phiDot;
    // sinc'(z)=-int_0^1 t sin(t z) dt
    lj.g[0] = 3 * r * sinc / (1 - r) +
              halfPi / (1 - r) * B(0).extra(angle.upperabs() / 3) * phiDot;
    array<D, 4> a{ext[0] * csj + ext[1] * snj, ext[5] * csj - ext[4] * snj,
                  ext[3] * csj - ext[2] * lj, ext[6] * csj + ext[7] * lj};
    for (int j = 0; j < 2; j++)
      for (int i = 0; i < 4; i++)
        emit("P" + to_string(i) + to_string(j), a[i].g[j]);
    cout << "success\n";
  }
};
} // namespace
int main(int argc, char **argv) {
  try {
    test(argc == 2, "one cell index required");
    int i = stoi(argv[1]);
    test(to_string(i) == argv[1], "index");
    bits = 160;
    cout << "sensitivity 1 " << i << "\n";
    Problem(i).solve();
  } catch (const exception &e) {
    cerr << e.what() << "\n";
    return 2;
  }
}