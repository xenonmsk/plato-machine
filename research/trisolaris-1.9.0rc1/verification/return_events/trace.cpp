// An independent event pass on a pre-enclosed normalized rest launch.
// Recovers projected observables using the existing all-Arb trajectory.
#define TRISOLARIS_WEIGHTED
#include "../arb_euler/flow.hpp"
#include "events.hpp"

int main(int argc, char **argv) {
  try {
    test(argc == 13, "usage: trace x y T m1 m2 m3 radius_bits mass_bits prec "
                     "state_order tangent_order fraction");
    int r = stoi(argv[7]), mb = stoi(argv[8]);
    bits = stoi(argv[9]);
    degree = stoi(argv[10]);
    variational = stoi(argv[11]);
    fraction = stod(argv[12]);
    test(r >= 24 && r < 500 && mb >= 0 && mb <= 500 && bits >= 130 &&
             bits <= 640 && degree >= 22 && degree <= 150 &&
             variational >= 10 && variational <= degree && fraction >= .005 &&
             fraction <= .09,
         "invalid profile");
    const B x = B::parse(argv[1]), y = B::parse(argv[2]),
            half = B::parse(argv[3]) / 2;
    B dm = mb ? B::pow2(-mb) : B(0);
    set_masses(B::parse(argv[4]).extra(dm), B::parse(argv[5]).extra(dm),
               B::parse(argv[6]).extra(dm));
    B rad = B::pow2(-r);
    State init{-B(1) / 2 - x, -y, B(1) / 2 - x, -y, 0, 0, 0, 0};
    State ext{rad, rad, rad, rad, 0, 0, 0, 0};
    Trajectory tr(init, ext);
    EventMonitor monitor;
    B left = half.mid(), t;
    while (true) {
      double prop = tr.scale();
      test(isfinite(prop) && prop > 1e-18, "step too small");
      bool final = left.approx() <= 1.05 * prop;
      B h = final ? left : B::dbl(prop);
      State a = tr.range(), z;
      tube(z, a, (h / 2).extra(h / 2));
      tr.step(h);
      // Rest exclusion is checked by the linked orbit receipt.
      tr.suffix = false;
      tr.final_sign_steps = 0;
      monitor.step(a, tr.range(), z, h, t);
      test(monitor.failure.empty(), monitor.failure.c_str());
      t = t + h;
      if (final)
        break;
      left = left - h;
      test(tr.chain.steps < 100000, "time limit");
    }
    State z;
    tube(z, tr.range(), B(0).extra(half.rad() + rad));
    monitor.finish(z, half.extra(rad));
    monitor.write(cout);
    test(monitor.done, "end unresolved");
    return 0;
  } catch (const exception &err) {
    cerr << "inconclusive: " << err.what() << "\n";
    return 2;
  }
}
