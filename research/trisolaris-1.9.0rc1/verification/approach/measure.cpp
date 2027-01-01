// Independent flow replay conditional on the selected periodic root.
#define TRISOLARIS_WEIGHTED
#define APPROACH_NODES
#include "../arb_euler/flow.hpp"
#include "extrema.hpp"

int main(int argc, char **argv) {
    try {
        test(argc == 13, "expected x y half mass1 mass2 mass3 bits N M radius_bits step mass_bits");
        bits = stoi(argv[7]);
        degree = stoi(argv[8]);
        variational = stoi(argv[9]);
        const int rb = stoi(argv[10]), mb = stoi(argv[12]);
        fraction = stod(argv[11]);
        test(bits >= 128 && bits <= 640 && 24 <= degree && degree <= 150 &&
                 variational >= 12 && variational <= degree && rb >= 30 && rb < bits - 12 &&
                 fraction >= .005 && fraction <= .15 && (!mb || (mb >= 12 && mb < bits - 6)),
             "invalid profile");
        B radius = B::pow2(-rb);
        B x = B::parse(argv[1]), y = B::parse(argv[2]), half = B::parse(argv[3]);
        test(arb_is_exact(x.a) && arb_is_exact(y.a) && arb_is_exact(half.a) &&
                 radius < y && radius < half, "expected exact dyadic centre");
        B dm = mb ? B::pow2(-mb) : B(0);
        set_masses(B::parse(argv[4]).extra(dm), B::parse(argv[5]).extra(dm),
                   B::parse(argv[6]).extra(dm));
        fraction /= std::sqrt(max({masses[0].approx(), masses[1].approx(), masses[2].approx()}));
        State ext{radius, radius, radius, radius, 0, 0, 0, 0};
        State initial{-B(1) / 2 - x, -y, B(1) / 2 - x, -y, 0, 0, 0, 0};
        Trajectory tr(initial, ext);
        ApproachMonitor monitor;
        B left = half, elapsed;
        while (true) {
            double h = tr.scale();
            test(isfinite(h) && h > 1.e-18, "step underflow");
            bool last = left.approx() <= h * 1.05;
            B step = last ? left : B::dbl(h);
            test(step.positive() && tr.chain.steps < 100000, "invalid step");
            State start = tr.range(), z;
            tube(z, start, (step / 2).extra(step / 2));
            tr.step(step);
            monitor.step(start, tr.range(), z, step, elapsed);
            elapsed = elapsed + step;
            if (tr.chain.steps == 1) {
                test(!last && tr.final_sign_steps == 1 && tr.suffix, "unresolved initial rest");
                tr.final_sign_steps = 0;
                tr.suffix = false;
            }
            if (last) break;
            left = left - step;
        }
        State terminal;
        tube(terminal, tr.range(), B(0).extra(radius));
        monitor.finish(terminal, half.extra(radius));
        monitor.write(cout);
    } catch (const exception &e) {
        cerr << "inconclusive: " << e.what() << "\n";
        return 2;
    }
}
