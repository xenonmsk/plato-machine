// Regularized outer displacement and tangent endpoint projections.
#include "fixed.hpp"
namespace {
B width(int n) { return B(-n * (S >> 16), n * (S >> 16)); }
template <int m> struct Family {
  static constexpr int N = 12;
  using F = Flow<m, N, true>;
  using T = typename F::T;
  using State = typename F::State;
  F f;
  B base_time, phi, lambda, tan, r, extension;
  I separation = S, lift = S, rate = S;
  void guard(const State &z) {
    B x = z[0].val(), y = z[1].val(), u = B(1) + sq(r) * z[2].val(),
      v = z[3].val();
    B R = sq(x) + sq(y), E = sq(u) + sq(r * v);
    B lo = B(958) / 1000, hi = B(1042) / 1000;
    B offset = f.eps.val() * hi / 2;
    separation = min({separation, (R - sq(lo)).l, (sq(hi) - R).l,
                      (E - sq(lo + offset)).l, (sq(hi - offset) - E).l});
    B xi = x * z[5].val() - y * z[4].val();
    B eta = u * z[7].val() - sq(r) * v * z[6].val();
    B H = base_time + extension;
    lift = min({lift, (R * B(3) - H * xi).l,
                (E * B(3) / 2 - H * B(0, r.magnitude()) * eta).l});
    rate = min({rate, xi.l, eta.l, (xi * E - r * eta * R).l});
    check(separation > 0 && lift > 0 && rate > 0, "geometry");
  }
  void run(B pi, B wind, B mid, B d, B tan0, B alpha) {
    r = wind;
    B halfPi = pi / 2;
    B normal = halfPi * (B(1) - r).inv();
    phi = normal * r;
    B phi2(0, sq(phi).r);
    lambda = normal * (B(1) - phi2 / 2).inv();
    tan = r * lambda;
    B base = halfPi * (B(1) - mid).inv();
    B deviation = phi - base * mid;
    check(deviation.l <= 0 && deviation.r >= 0, "angle slab");
    extension = deviation + width(350);
    this->base_time = base;
    f.ratio = r;
    T M(B(1) + (m > 1 ? width(3280) : B(0)), 3);
    f.eps = M * d;
    f.weight = M * M * M * alpha * sq(r);
    f.outer = (T(0) - M * M * M) / 2;
    T V(B(1) + (m > 1 ? width(214) : B(0)), 1);
    T W(B(1) + (m > 1 ? width(1830) : B(0)), 2);
    State z{1, 0, 0, 0, 0, V, 0, W};
    B h = base / steps;
    for (int i = 0; i < steps; i++) {
      auto tube = f.cover(z, h);
      guard(tube);
      f.expand(tube, h, N);
      auto next = f.c[N];
      f.expand(z, h, N - 1);
      for (int j = N - 1; j >= 0; j--)
        for (int k = 0; k < 8; k++)
          next[k] = next[k] + f.c[j][k];
      z = next;
    }
    auto tube = f.cover(z, extension);
    guard(tube);
    f.expand(tube, B(1), 1);
    auto res = [&](const State &a, bool rate) {
      return array<T, 4>{a[0] + a[1] * tan, a[5] - a[4] * tan,
                         a[3] - (a[2] * sq(r) + T(int(!rate))) * lambda,
                         a[6] + a[7] * lambda};
    };
    auto val = res(tube, false), tau = res(f.c[1], true);
    if constexpr (m == 1) {
      B sec2 = B(1) + B(0, sq(tan).r);
      write(z[0].val() + z[1].val() * tan0 +
            deviation * (tau[0].val() + tube[1].val() * sec2));
      write(z[5].val() - z[4].val() * tan0 +
            deviation * (tau[1].val() - tube[4].val() * sec2));
      write(val[2].val());
      write(val[3].val());
    } else {
      for (int i = 0; i < 4; i++) {
        for (int j = 1; j < 4; j++)
          write(val[i].b[j]);
        write(tau[i].val());
      }
      B x = tube[0].val(), y = tube[1].val(), u = B(1) + tube[2].val() * sq(r);
      B orientation1 = y - tan * x, orientation2 = u + tube[3].val() * r * tan;
      check(orientation1.l > 0 && orientation2.l > 0, "orientation");
      for (auto g : {separation, lift, rate, orientation1.l, orientation2.l})
        write(B(g, g));
    }
  }
};
} // namespace
int main() {
  try {
    B pi = read(), r = read(), mid = read(), d = read(), tan0 = read(),
      alpha = read();
    check(pi.l > 3 * S && pi.r < 4 * S, "pi input");
    std::cout << "regular 1 202 64 12 48\n";
    Family<1>().run(pi, r, mid, d, tan0, alpha);
    Family<4>().run(pi, r, mid, d, tan0, alpha);
    std::cout << "ok\n";
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
}
