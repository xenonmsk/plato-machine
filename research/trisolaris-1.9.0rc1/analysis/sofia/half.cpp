// Validated Euler half-twist to Euler half-twist flight, with no brake.
#include "../../verification/arb_euler/flow.hpp"

int main(int argc, char **argv) {
    try {
        test(argc == 9, "expected vx vy T bits degree variational radius_bits fraction");
        bits = stol(argv[4]);
        degree = stoi(argv[5]);
        variational = stoi(argv[6]);
        int exp = stoi(argv[7]);
        fraction = stod(argv[8]);
        test(bits >= 96 && bits <= 640 && exp >= 24 && exp < bits - 16, "profile");
        B x = B::parse(argv[1]).mid(), y = B::parse(argv[2]).mid();
        B t = B::parse(argv[3]).mid() / 2, r = B::pow2(-exp);
        State s{-1, 0, 1, 0, x * 3, y * 3, x * 3, y * 3};
        State widths{0, 0, 0, 0, r * 3, r * 3, r * 3, r * 3};
        auto f = validated_flight(s, widths, t, r, false);
        auto put = [](const B &z) {
            test(arb_is_finite(z.a), "nonfinite bound");
            cout << z.dump() << '\n';
        };
        cout << f.steps << '\n';
        for (auto &v : {x, y, t, r, f.distance})
            put(v);
        for (auto &row : {f.point, f.box, f.rhs})
            for (auto &v : row)
                put(v);
        for (auto &row : f.jac)
            for (auto &v : row)
                put(v);
    } catch (const exception &e) {
        cerr << e.what() << '\n';
        return 2;
    }
}
