// Rest-to-rest shooting for three labelled, positive masses in the plane.
// A numerical diagnostic. All acceptance thresholds are empirical.
#include "_flight.cpp"

namespace {
using Six = std::array<Jet, 6>;
using Mass = std::array<Real, 3>;

Real third() { return Real(1.) / Real(3.); }

// q tracks displacement from the arithmetic mean so that q3 = -q1 - q2
// and the standard Taylor pair-distance recurrence is independent of mass.
struct RestStep : TaylorStep {
    double advance(const State& s, const Mass& m) {
        for (int i = 0; i < 4; ++i) {
            q[0][i] = s[i];
            q[1][i] = s[i + 4];
        }
        const Real unit = third();
        for (int k = 0; k < order; ++k) {
            Jet f[3][2];
            for (int pair = 0; pair < 3; ++pair) force(pair, k, f[pair]);
            const Real scale = Real(1.) / ((k + 1) * (k + 2));
            for (int d = 0; d < 2; ++d) {
                const Jet a = f[2][d] * m[1] - f[1][d] * m[2];
                const Jet b = -f[2][d] * m[0] - f[0][d] * m[2];
                const Jet c = f[1][d] * m[0] + f[0][d] * m[1];
                const Jet mean = (a + b + c) * unit;
                q[k + 2][d] = (a - mean) * scale;
                q[k + 2][d + 2] = (b - mean) * scale;
            }
        }
        double last = 0;
        for (int i = 0; i < 4; ++i) {
            last = std::max(last, std::abs(double(q[order][i].value)));
            last = std::max(last, (order + 1) * std::abs(double(q[order + 1][i].value)));
        }
        return std::pow(tolerance / last, 1. / order);
    }
};

struct Frame {
    Mass m;
    Real inv_mass;
    std::array<Jet, 2> origin;
    State initial;

    Frame(const double* p, const double* mass) {
        for (int i = 0; i < 3; ++i) m[i] = mass[i];
        inv_mass = Real(1.) / (m[0] + m[1] + m[2]);
        for (int d = 0; d < 2; ++d) {
#ifdef COMPENSATED
            Jet xy(Real(p[d], p[d + 2]));
#else
            Jet xy(p[d]);
#endif
            xy.grad[d] = 1;
            const Jet left(d ? 0 : -0.5), right(d ? 0 : 0.5);
            origin[d] = (left * m[0] + right * m[1] + xy * m[2]) * inv_mass;
            initial[d] = left - xy * third();
            initial[d + 2] = right - xy * third();
        }
    }

    // Reconstruct the physical frame using the stationary centre of mass.
    Six physical(const State& s, int offset) const {
        Six z;
        for (int d = 0; d < 2; ++d) {
            const Jet a = s[d + offset], b = s[d + offset + 2], c = -a - b;
            Jet shift = -(a * m[0] + b * m[1] + c * m[2]) * inv_mass;
            if (!offset) shift = shift + origin[d];
            z[d] = a + shift;
            z[d + 2] = b + shift;
            z[d + 4] = c + shift;
        }
        return z;
    }

    Jet dilate(const State& s) const {
        const Six q = physical(s, 0), v = physical(s, 4);
        Jet result;
        for (int i = 0; i < 6; ++i) result = result + (q[i] - origin[i % 2]) * v[i] * m[i / 2];
        return result;
    }

    Real potential(const State& s) const {
        Real u = 0;
        for (int k = 0; k < 3; ++k) {
            const Real dx = separation(s, k, 0).value, dy = separation(s, k, 1).value;
            u = u + m[(k + 1) % 3] * m[(k + 2) % 3] / square_root(dx * dx + dy * dy);
        }
        return u;
    }

    Real twice_kinetic(const Six& v) const {
        Real k = 0;
        for (int i = 0; i < 6; ++i) k = k + m[i / 2] * v[i].value * v[i].value;
        return k;
    }

    bool event(const RestStep& step, double h, Jet& at, State& stop) const {
        double lo = 0, hi = h;
        for (int k = 0; k < 56; ++k) {
            const double mid = 0.5 * (lo + hi);
            if (double(dilate(step.evaluate(mid)).value) > 0)
                lo = mid;
            else
                hi = mid;
        }
        const State z = step.evaluate(lo);
        const Real u = potential(z);
        const Real slope = twice_kinetic(physical(z, 4)) - u;
        if (!(double(slope) < -1e-11 * double(u))) return false;
        // Add dt/dx and dt/dy at the moving section. The step history is
        // differentiated with its time mesh held fixed.
        at = Jet(lo) - dilate(z) * (Real(1.) / slope);
        if (!(double(at.value) > 0 && double(at.value) <= h)) return false;
        stop = step.evaluate(at);
        return true;
    }

    double limit(const State& s) const {
        double h = INFINITY;
        for (int pair = 0; pair < 3; ++pair) {
            const double d = std::sqrt(distance2(s, pair));
            const double mu = double(m[(pair + 1) % 3] + m[(pair + 2) % 3]);
            h = std::min(h, std::sqrt(d * d * d / mu));
            double speed2 = 0;
            for (int j = 0; j < 2; ++j) {
                const int d1 = 2 * ((pair + 1) % 3) + j, d2 = 2 * ((pair + 2) % 3) + j;
                auto value = [&](int i) {
                    return i < 4 ? s[4 + i].value : -s[i].value - s[i + 2].value;
                };
                const double speed = double(value(d1) - value(d2));
                speed2 += speed * speed;
            }
            if (speed2 > 0) h = std::min(h, d / std::sqrt(speed2));
        }
        return 0.25 * h;
    }
};

struct Checks {
    Real initial_u;
    double clearance = INFINITY, energy = 0, angular = 0;

    bool observe(const Frame& frame, const State& state) {
        for (int k = 0; k < 3; ++k) {
            const double d = std::sqrt(distance2(state, k));
            if (!(std::isfinite(d) && d > 1e-7)) return false;
            clearance = std::min(clearance, d);
        }
        const Six q = frame.physical(state, 0), v = frame.physical(state, 4);
        const Real delta = frame.twice_kinetic(v) * 0.5 - frame.potential(state) + initial_u;
        Real l = 0;
        for (int k = 0; k < 6; k += 2) {
            const Real x = (q[k] - frame.origin[0]).value;
            const Real y = (q[k + 1] - frame.origin[1]).value;
            l = l + frame.m[k / 2] * (x * v[k + 1].value - y * v[k].value);
        }
        const double e = std::abs(double(delta / initial_u));
        const double a = std::abs(double(l));
        if (!std::isfinite(e + a)) return false;
        energy = std::max(energy, e);
        angular = std::max(angular, a);
        return true;
    }

    void save(const Frame& frame, const State& state, Real t, int steps, double* out) const {
        out[0] = double(t);
#ifdef COMPENSATED
        out[1] = t.lo;
#else
        out[1] = 0;
#endif
        out[2] = clearance;
        out[3] = energy;
        out[4] = angular;
        out[5] = steps;
        const Six q = frame.physical(state, 0), v = frame.physical(state, 4);
        const Six start = frame.physical(frame.initial, 0);
        for (int j = 0; j < 6; ++j) {
            out[6 + j] = double(q[j].value);
            out[12 + j] = double(v[j].value);
            out[30 + j] = double(q[j].value - start[j].value);
            for (int d = 0; d < 2; ++d) out[18 + 2 * j + d] = double(v[j].grad[d]);
        }
    }
};
}  // namespace

// wanted > 0: first sampled maxima up to the horizon. wanted == 0:
// uninterrupted flight for a prescribed duration on a fresh mesh.
extern "C" int rest_flight(const double* p, const double* mass, int wanted, double horizon,
                           double tail, double safety, double* out, char* labels, int capacity) {
    Frame frame(p, mass);
    State s = frame.initial;
    Checks checks{frame.potential(s)};
    if (!checks.observe(frame, s)) return 3;
    RestStep step;
    Real t = 0;
#ifdef COMPENSATED
    const Real end(horizon, tail);
#else
    (void)tail;
    const Real end = horizon;
#endif
    int letters = 0;
    for (int k = 1; k <= 15000; ++k) {
        const double remaining = double(end - t);
        if (remaining <= 0) return 1;
        const double proposed = safety * std::min(step.advance(s, frame.m), frame.limit(s));
        if (!(std::isfinite(proposed) && proposed > 0)) return 2;
        const bool last = proposed >= remaining;
        const Real h = last ? end - t : Real(proposed);
        State post = step.evaluate(Jet(h));
        const double a = double(frame.dilate(s).value), b = double(frame.dilate(post).value);
        if (!std::isfinite(a + b)) return 3;
        if (wanted && a > 0 && b <= 0) {
            Jet at;
            State stop;
            if (!frame.event(step, double(h), at, stop)) return 4;
            Checks event = checks;
            if (!event.observe(frame, stop)) return 3;
            event.save(frame, stop, t + at.value, k, out);
            out += 36;
            if (--wanted == 0) return 0;
        }
        if (labels && area(s) * area(post) < 0) {
            if (letters >= capacity) return 6;
            labels[letters++] = char('0' + crossing(step, double(h), area(s)));
        }
        if (!checks.observe(frame, post)) return 3;
        t = t + h;
        s = post;
        if (last) {
            if (wanted) return 1;
            checks.save(frame, s, t, k, out);
            return 0;
        }
    }
    return 5;
}
