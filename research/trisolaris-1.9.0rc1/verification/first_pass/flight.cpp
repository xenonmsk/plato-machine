// Uncorrected terminal map on a prescribed release square and time interval.
// All forces, tangent coefficients and tail tests use the positive-mass kernel.
#define TRISOLARIS_WEIGHTED
#include "../arb_euler/flow.hpp"
#include "../return_proof/weighted.hpp"
#include <cfenv>
#include <memory>

namespace {
B grid(const char *s) {
    string num(s);
    test(num.size() <= 60 && num.find_first_not_of("-0123456789") == string::npos,
         "invalid integer");
    B v = B::parse(num) * B::pow2(-164);
    test(arb_is_exact(v.a), "input not exact");
    return v;
}

void put(const string &key, const B &v) {
    test(arb_is_finite(v.a), "nonfinite output");
    cout << key << " " << v.dump() << "\n";
}

template <int L, int G> void run(const B &x, const B &y, const B &tau, const B &r, const B &dt) {
    auto point = make_unique<fast::Weighted<L, false>>();
    auto tangent = make_unique<fast::Weighted<G, true>>();
    State start{-B(1) / 2 - x, -y, B(1) / 2 - x, -y, 0, 0, 0, 0};
    Trajectory tr(start, State{r, r, r, r, 0, 0, 0, 0});
    B left = tau, clear(1);
    while (true) {
        double proposal = tr.scale();
        test(isfinite(proposal) && proposal > 1e-17, "mesh unresolved");
        bool last = left.approx() <= proposal * 1.05;
        B h = last ? left : B::dbl(proposal);
        test(h.positive() && tr.chain.steps < 100000, "invalid step");
        State box = tr.range(), z, out;
        auto info = tube(z, box, (h / 2).extra(h / 2));
        clear = minimum(clear, info.nearest2);
        fast::Units units(tr.center, h);
        Matrix arc;
        point->position(tr.center, out, h, units, degree, true);
        tangent->tangent(box, arc, h, units, variational, true);
        for (int i = 0; i < 8; i++) {
            tr.center[i] = out[i].mid();
            arc.set(i, 8, B(0).extra(out[i].rad()));
        }
        arc.set(8, 8, 1);
        tr.accumulated = tr.chain.append(arc * tr.accumulated_initial());
        if (last)
            break;
        left = left - h;
    }
    State z;
    auto g = tube(z, tr.range(), B(0).extra(dt));
    clear = minimum(clear, g.nearest2);
    B eps = maximum(B(1), norm(g.g)) * dt;
    test(eps < B(1) / 2, "time extension unresolved");
    B distance = sqrt(clear).lower();
    test(distance.positive(), "distance unresolved");
    cout << "steps " << tr.chain.steps << "\n";
    put("distance", distance);
    put("x", x);
    put("y", y);
    put("half", tau);
    put("r", r);
    put("dt", dt);
    for (int j = 0; j < 3; j++) put("mass" + to_string(j + 1), masses[j]);
    auto vc = tr.point();
    for (int j = 0; j < 4; j++) {
        put("q" + to_string(j), z[j]);
        put("a" + to_string(j), g.f[4 + j]);
        put("v" + to_string(j), vc[4 + j]);
        put("s" + to_string(j), vc[j]);
    }
    for (int j = 0; j < 8; j++) {
        B bound;
        for (int i = 0; i < 8; i++) bound = maximum(bound, tr.accumulated.get(i, j).upperabs());
        for (int i = 0; i < 8; i++)
            put("U" + to_string(i) + to_string(j), tr.accumulated.get(i, j).extra(bound * 2 * eps));
    }
    cout << "success\n";
}
}
int main(int argc, char **argv) {
    try {
        test(std::fegetround() == FE_TONEAREST, "rounding mode");
        test(argc == 7, "expected profile x y half r dt (dyadic grid)");
        int profile = stoi(argv[1]);
        test(profile == 0 || profile == 1, "unknown profile");
        bits = profile ? 306 : 216;
        degree = profile ? 93 : 57;
        variational = profile ? 54 : 30;
        fraction = profile ? .071 : .090;
        set_masses(B(1), B::parse("0.7886"), B::parse("0.4065"));
        B x = grid(argv[2]), y = grid(argv[3]), t = grid(argv[4]), r = grid(argv[5]), dt = grid(argv[6]);
        test(r.positive() && dt.positive() && r < y && dt < t, "bad domain");
        if (profile)
            run<5, 3>(x, y, t, r, dt);
        else
            run<4, 2>(x, y, t, r, dt);
        return 0;
    } catch (const exception &e) {
        cerr << "unresolved: " << e.what() << "\n";
        return 2;
    }
}
