// Fixed positive masses, a unit base and an unknown upper vertex.
// The numerical centre finder is separate from every interval test.
#define TRISOLARIS_WEIGHTED
#include "../arb_euler/flow.hpp"
#ifdef ALL_ARB
#include "frame.hpp"
#else
#include "weighted.hpp"
#endif
#include <memory>
#include <cfenv>
#ifdef WITH_EVENTS
#include "../return_events/events.hpp"
#endif
#ifdef WITH_APPROACH
#include "../approach/extrema.hpp"
#endif

namespace {
State launch(const Triple &p) {
    return {-B(1) / 2 - p[0], -p[1], B(1) / 2 - p[0], -p[1], 0, 0, 0, 0};
}

struct Metric {
    B g11, g22, g12;
    Metric() {
        const auto &[a, b, c] = masses;
        const B total = a + b + c;
        g11 = a * (b + c) / total;
        g22 = b * (a + c) / total;
        g12 = -a * b / total;
    }
    // L = r cross p_r + s cross p_s. One velocity is redundant if its
    // coefficient in L stays strictly away from zero on the terminal tube.
    int pivot(const State &z, B &lever) const {
        const array<B, 4> coeff{-g11 * z[1] - g12 * z[3], g11 * z[0] + g12 * z[2],
                                -g12 * z[1] - g22 * z[3], g12 * z[0] + g22 * z[2]};
        int best = -1;
        for (int j = 0; j < 4; j++) {
            B v = absolute_lower(coeff[j]);
            if (lever < v) {
                lever = v;
                best = j;
            }
        }
        test(best >= 0 && lever.positive(), "angular momentum pivot unresolved");
        return best;
    }
    Matrix reverse(const Matrix &u) const {
        Matrix shape(8), inv(8), ut(8), flip(8);
        const auto &[a, b, c] = masses;
        for (int i = 0; i < 4; i++) {
            flip.set(i, i, 1);
            flip.set(i + 4, i + 4, -1);
            for (int j = 0; j < 4; j++)
                if ((i % 2) == (j % 2)) {
                    B cov = i == j ? (i < 2 ? g11 : g22) : g12;
                    B contr = 1 / c;
                    if (i == j)
                        contr = contr + 1 / (i < 2 ? a : b);
                    shape.set(i, j + 4, cov);
                    shape.set(i + 4, j, -cov);
                    inv.set(i, j + 4, -contr);
                    inv.set(i + 4, j, contr);
                }
        }
        arb_mat_transpose(ut.m, u.m);
        Matrix backward = inv * ut * shape;
        Matrix check = backward * u;
        for (int i = 0; i < 8; i++)
            for (int j = 0; j < 8; j++)
                test((check.get(i, j) - int(i == j)).has_zero(), "symplectic identity failed");
        return flip * backward * flip * u;
    }
};

void system(const State &point, const State &rate, const Matrix &u, int omit, Matrix &F,
            Matrix &J) {
    int row = 0;
    for (int i = 4; i < 8; i++)
        if (i - 4 != omit) {
            F.set(row, 0, point[i]);
            for (int j = 0; j < 2; j++)
                J.set(row, j, -u.get(i, j) - u.get(i, j + 2));
            J.set(row, 2, rate[i]);
            row++;
        }
}

B proposed_step(const Trajectory &tr, const B &left, bool &last) {
    double h = tr.scale();
    test(isfinite(h) && h > 1e-18, "step underflow");
    last = left.approx() <= h * 1.05;
    return last ? left : B::dbl(h);
}

#ifndef ALL_ARB
// A rigorous step encloses both the centre defect and the complete local tangent.
template <int L, int G> struct Stepper {
    fast::Weighted<L, false> q;
    fast::Weighted<G, true> v;
    Matrix arc(Trajectory &tr, const State &input, const B &h, bool proof) {
        fast::Units units(tr.center, h);
        State state;
        Matrix local;
        q.position(tr.center, state, h, units, degree, proof);
        v.tangent(input, local, h, units, variational, proof);
        for (int i = 0; i < 8; i++) {
            tr.center[i] = state[i].mid();
            if (proof)
                local.set(i, 8, B(0).extra(state[i].rad()));
            else
                for (int j = 0; j < 8; j++)
                    local.set(i, j, local.get(i, j).mid());
        }
        local.set(8, 8, 1);
        return local;
    }
};

Matrix advance(Trajectory &tr, const State &box, const B &h, bool proof) {
    static auto fast = make_unique<Stepper<3, 2>>();
    static auto full = make_unique<Stepper<4, 2>>();
    static auto extra = make_unique<Stepper<5, 3>>();
    if (bits <= 165)
        return fast->arc(tr, box, h, proof);
    if (bits <= 229)
        return full->arc(tr, box, h, proof);
    return extra->arc(tr, box, h, proof);
}

// Numerical Newton refinement. All validated steps are recomputed separately.
Triple correct(const Triple &p) {
    Trajectory tr(launch(p), State{});
    Matrix u;
    arb_mat_one(u.m);
    B left = p[2];
    for (int n = 0;; n++) {
        bool last;
        B h = proposed_step(tr, left, last);
        test(n < 100000 && h.positive(), "numerical step");
        Matrix local = advance(tr, tr.center, h, false);
        u = local * u;
        for (int i = 0; i < 8; i++)
            for (int k = 0; k < 8; k++)
                u.set(i, k, u.get(i, k).mid());
        if (last)
            break;
        left = (left - h).mid();
    }
    B lever;
    int omit = Metric().pivot(tr.center, lever);
    Matrix F(3), J(3), c(3);
    system(tr.center, field(tr.center).f, u, omit, F, J);
    test(arb_mat_inv(c.m, J.m, bits), "numerical inverse failed");
    Matrix change = c * F;
    Triple result;
    for (int i = 0; i < 3; i++) {
        result[i] = (p[i] - change.get(i, 0)).mid();
        test(arb_is_finite(result[i].a), "unresolved numerical correction");
    }
    return result;
}

#endif
B trace(const Matrix &m) {
    B a;
    arb_mat_trace(a.a, m.m, bits);
    test(arb_is_finite(a.a), "nonfinite trace");
    return a;
}

void report(const char *label, const B &b) {
    test(arb_is_finite(b.a), "nonfinite enclosure");
    cout << label << " " << b.dump() << "\n";
}

void verify(const Triple &p, const B &radius) {
    B elapsed;
#ifdef WITH_EVENTS
    EventMonitor events;
#endif
#ifdef WITH_APPROACH
    ApproachMonitor approach;
#endif
    B x = p[0].extra(radius), y = p[1].extra(radius), time = p[2].extra(radius);
    test(y.positive() && time.positive(), "invalid release or duration");
    State ext{radius, radius, radius, radius, 0, 0, 0, 0};
    Trajectory tr(launch(p), ext);
#ifdef ALL_ARB
    Frame frame(tr);
#endif
    B left = p[2];
    for (;;) {
        bool last;
        B step = proposed_step(tr, left, last);
        test(step.positive() && tr.chain.steps < 100000, "invalid step");
        auto start = tr.range();
        State z;
        auto geom = tube(z, start, (step / 2).extra(step / 2));
        // Intermediate near-rest maxima are common. Shorten a proposed
        // step until a nonzero velocity component excludes simultaneous
        // rest over its entire closed tube. Reject unresolved cases.
        if (tr.chain.steps && !last) {
            for (int k = 0;; k++) {
                bool maybe = true;
                for (int j = 4; j < 8; j++)
                    maybe &= z[j].has_zero();
                if (!maybe)
                    break;
                test(k < 64, "interior rest not excluded");
                step = step / 2;
                test(step.positive(), "interior refinement");
                geom = tube(z, start, (step / 2).extra(step / 2));
            }
        }
        tr.guard(geom, z);
#ifdef ALL_ARB
        frame.step(tr, step, start, z, geom);
#else
        Matrix local = advance(tr, start, step, true);
        tr.accumulated = tr.chain.append(local * tr.accumulated_initial());
#endif
#if defined(WITH_EVENTS) || defined(WITH_APPROACH)
        auto finish = tr.range();
#endif
#ifdef WITH_EVENTS
        events.step(start, finish, z, step, elapsed);
#endif
#ifdef WITH_APPROACH
        approach.step(start, finish, z, step, elapsed);
#endif
        elapsed = elapsed + step;
        if (tr.chain.steps == 1) {
            test(!last && tr.final_sign_steps == 1 && tr.suffix, "initial rest was not isolated");
            // D(0)=0 and D'<0 exclude another rest on the first step.
            // Only the terminal rest receives a suffix from now on.
            tr.suffix = false;
            tr.final_sign_steps = 0;
        }
        if (last)
            break;
        left = left - step;
    }
    State box;
    Geometry g = tube(box, tr.range(), B(0).extra(radius));
    tr.guard(g, box);
#ifdef WITH_EVENTS
    events.finish(box, time);
#endif
#ifdef WITH_APPROACH
    approach.finish(box, time);
#endif
    test(g.dilation_prime < B(0) && tr.final_sign_steps > 0, "terminal rest unresolved");
    B dt = maximum(B(1), norm(g.g)) * radius;
    test(dt < B(1) / 2, "duration uncertainty too large");
    Matrix u(8);
    for (int j = 0; j < 8; j++) {
        B m;
        for (int i = 0; i < 8; i++)
            m = maximum(m, tr.accumulated.get(i, j).upperabs());
        for (int i = 0; i < 8; i++)
            u.set(i, j, tr.accumulated.get(i, j).extra(m * 2 * dt));
    }
    Metric metric;
    B lever;
    int omit = metric.pivot(box, lever);
    Matrix F(3), J(3), inverse(3), base(3);
    system(tr.point(), g.f, u, omit, F, J);
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            base.set(i, j, J.get(i, j).mid());
    test(arb_mat_inv(inverse.m, base.m, bits), "singular shooting derivative");
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            inverse.set(i, j, inverse.get(i, j).mid());
    Matrix defect_matrix = inverse * J;
    for (int i = 0; i < 3; i++)
        defect_matrix.set(i, i, defect_matrix.get(i, i) - 1);
    B contraction = row_norm(defect_matrix), defect = row_norm(inverse * F);
    B q = contraction + defect / radius;
    if (!(q < B(1))) {
        cerr << "contraction " << contraction.show() << " offset/radius "
             << (defect / radius).show() << "\n";
        throw runtime_error("strict inclusion failed");
    }
    for (int i = 4; i < 8; i++)
        test(box[i].has_zero(), "terminal velocity inconsistent");
    const auto &[a, b, c] = masses;
    B binding =
        a * b + a * c / sqrt(sq(x + B(1) / 2) + sq(y)) + b * c / sqrt(sq(x - B(1) / 2) + sq(y));
    B tstar = time * 2 * binding * sqrt(binding);
    Matrix whole = metric.reverse(u);
    const B tr1 = trace(whole), tr2 = trace(whole * whole);
    // Reduced reciprocal pairs have sums z1 and z2. Four unit
    // multipliers arise from the two commuting first integrals.
    B sigma = tr1 - 4, discr = tr2 * 2 - sq(sigma);
    int unstable = (B(8) < absolute_lower(tr1) || B(8) < absolute_lower(tr2) || discr < B(0));
    int simple = 0;
    if (discr.positive()) {
        B lo = (sigma - sqrt(discr)) / 2, hi = (sigma + sqrt(discr)) / 2;
        simple = (B(-2) < lo && hi < B(2));
        unstable |= (B(2) < hi || lo < B(-2));
    }
    test(!(simple && unstable), "spectral tests disagree");
    cout << "steps " << tr.chain.steps << "\nterminal_steps " << tr.final_sign_steps << "\nomitted "
         << omit << "\nunstable " << unstable << "\nsimple " << simple << "\n";
    report("x", p[0]);
    report("y", p[1]);
    report("half", p[2]);
    report("mass1", a);
    report("mass2", b);
    report("mass3", c);
    report("contraction", contraction);
    report("defect", defect);
    report("normalized_bound", q);
    report("distance", sqrt(tr.closest2).lower());
    report("lever", lever);
    report("Dprime_upper", g.dilation_prime);
    report("T_star", tstar);
    report("binding_energy", binding);
    report("trace", tr1);
    report("trace2", tr2);
    report("discriminant", discr);
    report("rx", box[0]);
    report("ry", box[1]);
    report("sx", box[2]);
    report("sy", box[3]);
    // Publish enough dyadic intervals to reconstruct the entire shooting
    // calculation and characteristic polynomial over rational endpoints.
    for (int i = 0; i < 8; i++) {
        for (int j = 0; j < 8; j++)
            report(("U" + to_string(i) + to_string(j)).c_str(), u.get(i, j));
        if (i >= 4) {
            report(("a" + to_string(i - 4)).c_str(), g.f[i]);
            report(("v" + to_string(i - 4)).c_str(), tr.point()[i]);
        }
    }
    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            report(("C" + to_string(i) + to_string(j)).c_str(), inverse.get(i, j));
#ifdef WITH_EVENTS
    events.write(cout);
#endif
#ifdef WITH_APPROACH
    approach.write(cout);
#endif
    cout << "success\n";
}
} // namespace

int main(int argc, char **argv) {
    try {
        test(std::fegetround() == FE_TONEAREST, "rounding mode");
        test(argc == 14,
             "expected x y T m1 m2 m3 bits N M radius_bits step_factor corrections mass_bits");
        bits = stoi(argv[7]);
        degree = stoi(argv[8]);
        variational = stoi(argv[9]);
        int r = stoi(argv[10]), iterations = stoi(argv[12]), massbits = stoi(argv[13]);
        fraction = stod(argv[11]);
        test(bits >= 128 && bits <= 320 && degree >= 24 && degree <= 110 && variational >= 12 &&
                 variational <= degree && r >= 30 && r < bits - 12 && fraction >= .005 &&
                 fraction <= .15 && iterations >= 0 && iterations <= 4 &&
                 (!massbits || (massbits >= 12 && massbits < bits - 6)),
             "invalid profile");
        Triple m{B::parse(argv[4]), B::parse(argv[5]), B::parse(argv[6])};
        Triple p{B::parse(argv[1]).mid(), B::parse(argv[2]).mid(), (B::parse(argv[3]) / 2).mid()};
        test(p[1].positive() && p[2].positive(), "nonpositive y or period");
        set_masses(m[0].mid(), m[1].mid(), m[2].mid());
        const double factor =
            fraction / std::sqrt(max({m[0].approx(), m[1].approx(), m[2].approx()}));
#ifdef ALL_ARB
        test(!iterations, "Arb replay needs an external numerical centre");
#else
        for (int i = 0; i < iterations; i++) {
            int n = degree, k = variational;
            degree = min(n, 35 + 7 * i);
            variational = min(k, 19 + 4 * i);
            fraction = min(.125, factor * 1.2);
            p = correct(p);
            degree = n;
            variational = k;
        }
#endif
        fraction = factor;
        if (massbits)
            for (auto &v : m)
                v = v.extra(B::pow2(-massbits));
        set_masses(m[0], m[1], m[2]);
        verify(p, B::pow2(-r));
        return 0;
    } catch (const exception &e) {
        cerr << "inconclusive: " << e.what() << "\n";
        return 2;
    }
}
