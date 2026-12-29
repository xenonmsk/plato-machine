// Search for possible brakes without a period estimate. Use the same
// Taylor recurrence as the local solver, with different initial derivatives.
#include "_flight.cpp"

namespace {
double separation_squared(const State& state) {
    double r = distance2(state, 0);
    for (int j = 1; j < 3; ++j) r = std::min(r, distance2(state, j));
    return r;
}
}  // namespace

// Each populated row is [time, clearance, four triples (velocity, dx, dy)].
// Rows are chronological. A failure preserves all earlier event rows.
extern "C" int maxima(double vx, double vy, double horizon, int count, double* out) {
    const double scale = 2.5 - 3 * (vx * vx + vy * vy);
    if (!(scale > 0 && horizon > 0 && count > 0)) return 1;
    const double cutoff = 1e-7 / scale;
    Jet x(vx), y(vy);
    // Column zero is reserved for the implicit event time derivative.
    x.grad[1] = y.grad[2] = 1;
    State s = {-1, 0, 1, 0, x, y, x, y};
    Real t = 0;
    double minimum = 1;
    TaylorStep step;
    for (int k = 0; k < 6000; ++k) {
        if (double(t) >= horizon) return 1;
        double h = step.build(s);
        if (!(h > 1e-12 && std::isfinite(h))) return 2;
        h = std::min(h, horizon - double(t));
        State next = step.evaluate(h);
        const double a = double(dilation(s).value);
        const double b = double(dilation(next).value);
        if (!(std::isfinite(a) && std::isfinite(b))) return 2;
        if (a > 0 && b <= 0) {
            double event = h;
            State stop;
            if (!section_time(step, event, stop)) return 3;
            minimum = std::min(minimum, separation_squared(stop));
            if (!(minimum > cutoff * cutoff)) return 4;
            if (double(t + event) > horizon) return 1;
            *out++ = double(t + event);
            *out++ = std::sqrt(minimum);
            for (int j = 4; j < 8; ++j) {
                *out++ = double(stop[j].value);
                *out++ = double(stop[j].grad[1]);
                *out++ = double(stop[j].grad[2]);
            }
            if (--count == 0) return 0;
        }
        minimum = std::min(minimum, separation_squared(next));
        if (!(minimum > cutoff * cutoff)) return 4;
        // Follow the original time grid. The derivative of the interpolated
        // maximum above only belongs to the returned row.
        t = t + h;
        s = next;
    }
    return 5;
}
