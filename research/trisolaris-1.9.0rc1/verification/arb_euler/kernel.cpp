#include "flow.hpp"
namespace {
// In relative coordinates (q,v), p = Gv, G = [[2I,-I],[-I,2I]]/3.
// The inverse is J_G^{-1} U^t J_G. The time reversal R flips v;
// the symmetry S negates and interchanges the two relative vectors.
B trace_at_period(const Trajectory &orbit, const B &dt, bool second) {
    Matrix u(8), jt(8), omega(8), inverse_omega(8), S(8), R(8), check_id(8);
    for (int j = 0; j < 8; j++) {
        B col;
        for (int i = 0; i < 8; i++)
            col = maximum(col, orbit.accumulated.get(i, j).upperabs());
        for (int i = 0; i < 8; i++)
            u.set(i, j, orbit.accumulated.get(i, j).extra(dt * 2 * col));
        R.set(j, j, j < 4 ? 1 : -1);
        S.set(j, j ^ 2, -1);
    }
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 4; j++)
            if (i % 2 == j % 2) {
                B g = B(i == j ? 2 : -1) / 3;
                B gi = B(i == j ? 2 : 1);
                omega.set(i, j + 4, g);
                omega.set(i + 4, j, -g);
                inverse_omega.set(i, j + 4, -gi);
                inverse_omega.set(i + 4, j, gi);
            }
    arb_mat_transpose(jt.m, u.m);
    Matrix inverse = inverse_omega * jt * omega;
    check_id = inverse * u;
    for (int i = 0; i < 8; i++)
        for (int j = 0; j < 8; j++)
            test((check_id.get(i, j) - int(i == j)).has_zero(), "inconsistent symplectic relation");
    Matrix half = S * R * inverse * R * u;
    Matrix whole = half * half;
    if (second)
        whole = whole * whole;
    B value;
    arb_mat_trace(value.a, whole.m, bits);
    return value;
}

void verify(B vx, B vy, B target, int r, bool verbose) {
    B rad = B::pow2(-r);
    vx = vx.mid();
    vy = vy.mid();
    target = target.mid();
    B x = vx.extra(rad), y = vy.extra(rad), time = target.extra(rad);
    B energy = B(5) / 2 - (sq(x) + sq(y)) * 3;
    test(x.positive() && y.positive() && time.positive() && energy.positive(),
         "outside Euler chart");
    Trajectory orbit(vx, vy, rad);
    B left = target;
    while (true) {
        double h = orbit.scale();
        test(isfinite(h) && h > 1e-16, "step underflow");
        bool last = left.approx() <= h * 1.1;
        B step = last ? left : B::dbl(h);
        test(step.positive(), "nonpositive step");
        orbit.step(step);
        if (verbose && (orbit.chain.steps % 100 == 0 || last)) {
            B e, w;
            for (int k = 0; k < 8; k++) {
                e = maximum(e, orbit.accumulated.get(k, 8).upperabs());
                w = maximum(w, orbit.range()[k].rad());
            }
            cerr << "step " << orbit.chain.steps << " remaining " << (left - step).approx()
                 << " local error " << e.approx() << " width " << w.approx() << " separation "
                 << sqrt(orbit.closest2).approx() << "\n";
        }
        if (last)
            break;
        left = left - step;
        test(orbit.chain.steps < 100000, "step limit");
    }

    State z;
    auto terminal = tube(z, orbit.range(), B(0).extra(rad));
    orbit.guard(terminal, z);
    test(terminal.dilation_prime < B(0), "unresolved terminal brake");
    auto slope = maximum(B(1), norm(terminal.g));
    B dt = slope * rad;
    test(dt < B(1) / 2, "terminal time interval too large");
    B dmax;
    for (int k = 0; k < 8; k++)
        for (int j = 0; j < 2; j++)
            dmax = maximum(dmax, orbit.deriv(k, j).upperabs());
    B perturb = dt * 2 * dmax;

    // For zero total momentum the coefficient vector of 3L in (u,w).
    array<B, 4> angular{z[3] - z[1] * 2, z[0] * 2 - z[2], z[1] - z[3] * 2, z[2] * 2 - z[0]};
    B lever;
    int omit = -1;
    for (int j = 0; j < 4; j++) {
        auto a = absolute_lower(angular[j]);
        if (lever < a) {
            omit = j;
            lever = a;
        }
    }
    test(omit >= 0 && lever.positive(), "angular elimination unresolved");
    Matrix derivative(3), base(3), f(3), inverse(3);
    int line = 0;
    for (int i = 4; i < 8; i++)
        if (i != 4 + omit) {
            auto residual = orbit.center[i] + orbit.accumulated.get(i, 8);
            f.set(line, 0, residual);
            for (int k = 0; k < 2; k++)
                derivative.set(line, k, orbit.deriv(i, k).extra(perturb));
            derivative.set(line, 2, terminal.f[i]);
            for (int k = 0; k < 3; k++)
                base.set(line, k, derivative.get(line, k).mid());
            line++;
        }
    test(arb_mat_inv(inverse.m, base.m, bits), "singular shooting derivative");
    for (int a = 0; a < 3; a++)
        for (int b = 0; b < 3; b++)
            inverse.set(a, b, inverse.get(a, b).mid());
    Matrix error = inverse * derivative;
    for (int i = 0; i < 3; i++)
        error.set(i, i, error.get(i, i) - 1);
    B contraction = row_norm(error);
    B defect = row_norm(inverse * f);
    B Q = contraction + defect / rad;
    if (verbose)
        cerr << "contraction " << contraction.show() << " offset " << defect.show()
             << " normalized " << Q.show() << "\n";
    test(Q < 1, "failed contraction");
    B tstar = time * 4 * energy * sqrt(energy);
    auto report = [](const char *key, const B &val) {
        test(arb_is_finite(val.a), "invalid output");
        cout << key << " " << val.dump() << "\n";
    };
    cout << "steps " << orbit.chain.steps << "\n" << "omitted " << omit << "\n";
    cout << "terminal_steps " << orbit.final_sign_steps << "\n";
    report("vx", vx);
    report("vy", vy);
    report("quarter", target);
    report("T_star", tstar);
    report("contraction", contraction);
    report("normalized_bound", Q);
    report("defect", defect);
    report("distance", sqrt(orbit.closest2).lower());
    report("lever", lever);
    report("Dprime_upper", -absolute_lower(terminal.dilation_prime));
    B tr = trace_at_period(orbit, dt, false);
    B tr2 = trace_at_period(orbit, dt, true);
    report("trace", tr);
    report("trace2", tr2);
    cout << "unstable " << int(B(8) < absolute_lower(tr) || B(8) < absolute_lower(tr2)) << "\n";
    if (verbose)
        cerr << "trace " << tr.show() << "\n";
    cout << "success\n";
}
} // namespace

int main(int argc, char **argv) {
    try {
        test(argc == 9 || argc == 10,
             "usage: kernel vx vy T bits degree variational radius_bits fraction [verbose]");
        bits = stol(argv[4]);
        degree = stoi(argv[5]);
        variational = stoi(argv[6]);
        int r = stoi(argv[7]);
        fraction = stod(argv[8]);
        test(bits >= 96 && bits <= 640 && degree >= 16 && degree <= 150 && variational >= 8 &&
                 variational <= degree && r >= 20 && r < bits - 12 && fraction >= 0.005 &&
                 fraction <= 0.15,
             "invalid profile");
        verify(B::parse(argv[1]), B::parse(argv[2]), B::parse(argv[3]) / 4, r, argc == 10);
    } catch (const exception &e) {
        cerr << "inconclusive: " << e.what() << "\n";
        return 2;
    }
}
