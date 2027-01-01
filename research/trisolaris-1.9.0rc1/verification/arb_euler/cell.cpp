// Enclose a complete family of initial velocities up to a finite time.
// This is separate from the Newton inclusion for one symmetric orbit.
#include "flow.hpp"

int main(int argc, char **argv) {
    try {
        test(argc == 5, "usage: cell vx vy radius_bits T_star_limit");
        bits = 164;
        degree = 40;
        variational = 25;
        fraction = .055;
        int r = stoi(argv[3]);
        test(3 <= r && r <= 120, "invalid cell radius");
        const B x = B::parse(argv[1]), y = B::parse(argv[2]), half = B::pow2(-r);
        const B limit = B::parse(argv[4]);
        const B vx = x.extra(half), vy = y.extra(half);
        const B e = B(5) / 2 - (sq(vx) + sq(vy)) * 3;
        test(vx.positive() && vy.positive() && limit.positive() && e.positive(),
             "cell crosses chart limits");
        B duration = (limit / (e * sqrt(e) * 4)).upperabs();
        State initial{-1, 0, 1, 0, x * 3, y * 3, x * 3, y * 3};
        State radii{0, 0, 0, 0, half * 3, half * 3, half * 3, half * 3};
        auto proof = validated_flight(initial, radii, duration, B(0), false);
        cout << "duration " << duration.dump() << "\n"
             << "distance " << proof.distance.dump() << "\nsteps " << proof.steps << "\nsuccess\n";
    } catch (const exception &e) {
        cerr << "inconclusive: " << e.what() << "\n";
        return 2;
    }
}
