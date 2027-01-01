// Reject earlier fixed points of the Euler reversor through half the
// candidate Euler-to-Euler time. Uses the same box as half.cpp.
#include "../../verification/arb_euler/flow.hpp"

namespace {
B separation(const State &q) {
    B d;
    for (int i = 0; i < 2; ++i) {
        d = maximum(d, absolute_lower(q[i] + q[i + 2]));
        d = maximum(d, absolute_lower(q[i + 4] - q[i + 6]));
    }
    return d;
}
void exclude(B x, B y, B t, B r) {
    Trajectory orbit(x, y, r);
    B left = (t + r) / 2;
    test(r < t, "time");
    B margin(1);
    int excluded = 0;
    for (;;) {
        double proposal = orbit.scale();
        test(isfinite(proposal) && proposal > 1e-16, "step size");
        B h = B::dbl(proposal);
        for (;;) {
            State z;
            tube(z, orbit.range(), (h / 2).extra(h / 2));
            B gap = orbit.chain.steps
                        ? separation(z)
                        : maximum(absolute_lower(z[4] + z[6]), absolute_lower(z[5] + z[7]));
            if (gap.positive()) {
                margin = minimum(margin, gap);
                break;
            }
            h = h / 2;
            test(h.approx() > 1e-14, "possible earlier Euler instant");
        }
        ++excluded;
        if (left < h)
            break;
        orbit.step(h);
        left = left - h;
        test(excluded < 100000, "step limit");
    }
    cout << excluded << '\n' << margin.lower().dump() << '\n';
}
} // namespace

int main(int argc, char **argv) {
    try {
        test(argc == 9, "expected vx vy T bits degree variational radius_bits fraction");
        bits = stol(argv[4]);
        degree = stoi(argv[5]);
        variational = stoi(argv[6]);
        int exp = stoi(argv[7]);
        fraction = stod(argv[8]);
        test(bits >= 96 && bits <= 640 && degree >= 16 && degree <= 150 &&
                 variational >= 8 && variational <= degree && fraction >= .005 &&
                 fraction <= .15 && exp >= 24 && exp < bits - 16, "profile");
        exclude(B::parse(argv[1]).mid(), B::parse(argv[2]).mid(),
                B::parse(argv[3]).mid() / 2, B::pow2(-exp));
    } catch (const exception &e) {
        cerr << e.what() << '\n';
        return 2;
    }
}
