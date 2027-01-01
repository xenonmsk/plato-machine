// Analytic controls of the relative flow and three exact tangent directions.
#include "flow.hpp"

int main() {
    try {
        B pi;
        arb_const_pi(pi.a, bits);
        const B t = (pi / 6 + sqrt(B(3)) / 4) / sqrt(B(5) / 2);
        const B v = sqrt(B(5) / 6);
        const B d = B(3) / 4;
        State zero{};
        State y0{-1, 0, 1, 0, 0, 0, 0, 0};
        State expected{-d, 0, d, 0, v, 0, -v, 0};
        // Test the flow only. This endpoint is not a brake.
        auto f = validated_flight(y0, zero, t, B(0), true);
        auto compare = [](const B &found, const B &exact) {
            test(arb_overlaps(found.a, exact.a) && found.rad() < B::pow2(-38), "radial control");
        };
        for (int i = 0; i < 8; i++)
            compare(f.point[i], expected[i]);
        State rate = field(expected).f;
        for (int i = 0; i < 8; i++) {
            // The quarter-turn of a planar vector is its rotation derivative.
            B rotation = expected[i ^ 1] * (i % 2 ? 1 : -1);
            B scaling = expected[i] * (i < 4 ? 2 : -1) / 2 - rate[i] * t * 3 / 2;
            compare(f.jac[i][3] - f.jac[i][1], rotation);
            compare(f.jac[i][2] - f.jac[i][0], scaling);
            compare((f.jac[i][4] - f.jac[i][6]) * 5 / 4, rate[i]);
        }
        bool rejected = false;
        try {
            validated_flight(y0, zero, t, B(0), false);
        } catch (const runtime_error &) {
            rejected = true;
        }
        test(rejected, "did not detect the initial brake");
        cout << "Analytic radial solution, rotation, scaling, time shift and negative control passed.\n";
    } catch (const exception &e) {
        cerr << e.what() << "\n";
        return 1;
    }
}
