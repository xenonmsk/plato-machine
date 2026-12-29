// Numerical Fourier samples on a single, fixed energy surface.
// Each batch receives a caller-owned copy of both affine maps. There is no
// shared chart, distinguished first sample, or mutable solver state.
#ifndef COMPENSATED
#define COMPENSATED
#endif
#include "_flight.cpp"

namespace {
Real fixed_energy(Real vx, Real vy) {
    return (vx * vx + vy * vy) * Real(3) - Real(2.5);
}
}  // namespace

#ifndef SAMPLES_ONLY
// Each of the two 4-component charts has five coefficients per component
// (constant and four derivatives). Export each Real as a high and a low part.
extern "C" int center(double vx, double vy, double target, double* out, char* labels,
                      int capacity, double* affine) {
    Positions base[2];
    const Real energy = fixed_energy(vx, vy);
    if (!(double(energy) < 0)) return 1;
    int status = shoot(-1., 1., vx, vy, energy, false, target, out, labels, capacity, base);
    if (status) return status;
    auto save = [&](Real x) {
        *affine++ = x.hi;
        *affine++ = x.lo;
    };
    for (const auto& side : base) {
        for (const auto& coordinate : side) {
            save(coordinate.value);
            for (Real q : coordinate.grad) save(q);
        }
    }
    return 0;
}
#else
// Keep the offset through launch and affine subtraction. Passing a null
// affine pointer gives the raw chart for the delayed-subtraction control.
extern "C" int offsets(double vx, double vy, double target, double* out, char* labels,
                       int capacity, const double* affine, const double* delta, int count) {
    const Real energy = fixed_energy(vx, vy);
    if (!(double(energy) < 0)) return 1;
    for (int i = 0; i < count; ++i, delta += inputs, out += 2 * outputs, labels += 2 * capacity) {
        Positions sample[2];
        int status = shoot(Real(-1.) + delta[0], Real(1.) + delta[1], Real(vx) + delta[2],
                           Real(vy) + delta[3], energy, false, target, out, labels, capacity,
                           sample);
        if (status) return status;
        if (!affine) continue;
        const double* data = affine;
        auto load = [&]() {
            Real x(data[0], data[1]);
            data += 2;
            return x;
        };
        for (int side = 0; side < 2; ++side) {
            for (int j = 0; j < 4; ++j) {
                Real r = sample[side][j].value - load();
                for (int k = 0; k < inputs; ++k) r = r - load() * delta[k];
                out[side * outputs + j] = double(r);
            }
        }
    }
    return 0;
}
#endif
