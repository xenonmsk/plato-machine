#include "../arb_euler/flow.hpp"
#include "series.hpp"
#include <iostream>
#include <memory>
#include <random>

using namespace fast;
std::mt19937_64 rng(10356279);
template <int L> void run() {
  using W = F<L>;
  using X = typename W::X;
  using U = typename W::U;
  auto build = [&](int n) {
    U z = 0;
    for (int j = 0; j < L; j++)
      z = (z << 64) + rng();
    z = z & ((U(1) << (W::P + 3)) - 1);
    X x = X(z);
    if ((n % 7) == 0)
      x = 1;
    if ((n % 13) == 0)
      x = W::unit;
    if ((n % 19) == 0)
      x = 0;
    if ((n % 23) == 0)
      x = (W::unit << 3) - 1;
    if (rng() & 1)
      x = -x;
    return W{x, ldexp(double(rng() % 8), 20 - W::P), W::size(x)};
  };
  // Reuse each accumulator across four convolutions, including offsets,
  // sparse powers, both signs and the largest order accepted by integrate.
  auto control_rng = rng;
  for (int trial = 0; trial < 12; ++trial) {
    fast::Poly<L> a{}, b{};
    for (int i = 0; i < 110; ++i) {
      a[i] = build(i + trial);
      b[i] = build(3 * i + trial);
    }
    for (int k = 0; k < 110; ++k) {
      for (int w : {0, 1, 3}) {
        W expected = build(k + trial), actual = expected;
        for (int lap = 0; lap < 4; ++lap) {
          for (int i = (w ? 1 : 0); i <= k; ++i)
            expected.addmul(w ? a[i] * (2 * k + w * i) : a[i], b[k - i]);
          if (w == 0)
            accumulate_poly<L>(actual, a, b, k);
          if (w == 1)
            accumulate_poly<L, 1>(actual, a, b, k);
          if (w == 3)
            accumulate_poly<L, 3>(actual, a, b, k);
          test(expected.x == actual.x && expected.m == actual.m &&
                   expected.r == actual.r,
               "convolution mismatch");
          a.swap(b);
        }
      }
    }
  }
  rng = control_rng;
  std::cout << "limbs " << L << ", 15840 exact convolution comparisons\n";
  int count = 0;
  for (int k = 0; k < 800; k++) {
    W acc = W::zero();
    B ref[4];
    for (int j = 0; j < 32; j++) {
      W a = build(k + j), b = build(k * 4 + j);
      B aa = a.out().mid(), bb = b.out().mid(), ar = B::dbl(a.r),
        br = B::dbl(b.r);
      test(arb_is_exact(aa.a) && arb_is_exact(bb.a), "integer unpack");
      for (int n = 0; n < 4; n++)
        ref[n] = ref[n] + (aa + ar * ((n & 1) ? 1 : -1)) *
                              (bb + br * ((n & 2) ? 1 : -1));
      acc.addmul(a, b);
      count++;
    }
    acc.close();
    auto q = acc.out();
    for (int n = 0; n < 4; n++) {
      test(arb_is_exact(ref[n].a), "exact endpoints failed");
      test(arb_contains(q.a, ref[n].a), "not contained");
    }
  }
  std::cout << "limbs " << L << ", checked " << count << " products across "
            << (count / 32) << " distinct accumulations\n";
}
int main() {
  bits = 1040;
  run<2>();
  run<3>();
  run<4>();
  run<5>();
  run<6>();
  State rad;
  for (auto &x : rad)
    x = B::pow2(-77);
  for (auto p : {154, 216, 270, 320}) {
    bits = p;
    degree = 38;
    variational = 24;
    fraction = .055;
    for (int j = 1; j <= 4; j++) {
      B x = B(j) / 8, y = B(6 - j) / 8;
      State s{-1, 0, 1, 0, x * 3, y * 3, x * 3, y * 3};
      B dt = B(j) / 24;
      auto a = validated_flight(s, rad, dt, B::pow2(-74), false);
      auto b = fast::integrate(s, rad, dt, B::pow2(-74), false, true, true);
      for (int i = 0; i < 8; i++) {
        test(arb_overlaps(a.point[i].a, b.point[i].a), "point");
        test(arb_overlaps(a.box[i].a, b.box[i].a), "box");
        test(arb_overlaps(a.rhs[i].a, b.rhs[i].a), "rhs");
        for (int k = 0; k < 8; k++)
          test(arb_overlaps(a.jac[i][k].a, b.jac[i][k].a), "Jacobian");
      }
    }
    std::cout << "Four full overlaps at " << p << " bits\n";
  }
  return 0;
}
