// Four J=0 local charts. The seven-event shift and time reversal supply the
// rest.
#define main archived_main
#include "arc.cpp"
#undef main
#define archived_main pin_unused
// The canonical definitions from minimum.cpp are included by the build step.
#include "kernel.inc"
#undef archived_main

namespace {
const char *stamp[] = {"0", "2.30452475814533", "4.14210243077261",
                       "4.71708664500147"};
State physical(const State &z, B dt) {
  State box, ans;
  B width = dt.upperabs();
  auto slab = tube(box, z, B(0).extra(width));
  for (int j = 0; j < 8; j++)
    ans[j] = z[j] + dt * slab.f[j];
  return ans;
}
void run_at(int i, int n) {
  B nominal = B::parse(stamp[i]);
  auto tr = start(section(B::pow2(-76), true));
  B time;
  if (i)
    advance_to(tr, time, nominal);
  auto at = tr.range();
  State x = at;
  if (i) {
    auto h = B::pow2(-39);
    State box;
    tube(box, at, B(0).extra(h));
    test(sign(rate(box)) != 0, "event transversality");
    B dt = -alpha(at) / rate(box);
    test(dt.upperabs() < h, "event existence");
    // Monotonicity and the derivative lower bound bracket the zero.
    x = physical(at, dt);
  }
  cout << "index " << i << " radius " << n << " middle " << middle(x) << endl;
  State centre, ext;
  for (int j = 0; j < 8; j++) {
    // All printed centres are exact dyadic rationals.
    arb_set_round(centre[j].a, x[j].a, 84);
    centre[j] = centre[j].mid();
    ext[j] = B::pow2(-n);
    test((x[j] - centre[j]).upperabs() < ext[j], "event outside");
    cout << "axis " << j << " " << centre[j].dump() << endl;
    if (j >= 4)
      centre[j] = -centre[j];
  }
  Trajectory back(centre, ext);
  time = B(0);
  if (i)
    advance_to(back, time, nominal);
  State y = back.range();
  for (int j = 4; j < 8; j++)
    y[j] = -y[j];
  State box;
  B span = B::pow2(-32);
  tube(box, y, B(0).extra(span));
  test(rate(box).positive(), "orientation");
  B dt = -alpha(y) / rate(box);
  test(dt.upperabs() < span, "base event");
  y = physical(y, dt);
  test(middle(y) == 2, "base label");
  B D2 = sq(y[0]) + sq(y[1]);
  B l = 1 - (y[0] * y[2] + y[1] * y[3]) / D2;
  B I, rad;
  for (int j = 0; j < 3; j++) {
    B a = frame(y, j, 0), b = frame(y, j, 1);
    I = I + (sq(a) + sq(b)) / 3;
    rad = rad + (a * frame(y, j, 4) + b * frame(y, j, 5)) / 3;
  }
  B beta =
      (((1 - l) * y[4] - y[6]) * (-y[0]) + ((1 - l) * y[5] - y[7]) * (-y[1])) /
      sqrt(3 * I);
  B error = maximum((l - B::parse(l0)).upperabs(),
                    (sum_inverse(y) - B::parse(u0)).upperabs());
  error = maximum(error, maximum((rad / sqrt(I)).upperabs(), beta.upperabs()));
  cout << "error " << error.show(15) << endl;
  test(error < B::pow2(-43), "outside base cube");
}
} // namespace
int main(int argc, char **argv) {
  try {
    test(fegetround() == FE_TONEAREST, "rounding");
    bits = 224;
    degree = 46;
    variational = 28;
    fraction = .040;
    for (int i = 0; i < 4; i++)
      run_at(i, argc == 5 ? stoi(argv[i + 1]) : 58);
    cout << "PASS" << endl;
  } catch (const exception &e) {
    cerr << e.what() << endl;
    return 1;
  }
}
