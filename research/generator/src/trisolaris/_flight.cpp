// Numerical Taylor flow for a planar, equal-mass Euler section.
// The third position and velocity follow from the centre-of-mass constraint.
#include <algorithm>
#include <array>
#include <cmath>

namespace {

#ifdef COMPENSATED
// Use a pair of doubles for each state component when the cheaper flight
// cannot resolve the local coefficients. This is numerical error reduction,
// not directed rounding. The public interface still uses binary64.
struct Real {
    double hi, lo;
    Real(double hi = 0, double lo = 0) : hi(hi), lo(lo) {}
    explicit operator double() const { return hi; }

    static Real normalize(double a, double b) {
        const double s = a + b;
        const double u = s - a;
        return {s, (a - (s - u)) + (b - u)};
    }
    Real operator+(Real b) const {
        const auto sum = normalize(hi, b.hi);
        return normalize(sum.hi, (lo + b.lo) + sum.lo);
    }
    Real operator-() const { return {-hi, -lo}; }
    Real operator-(Real b) const { return *this + (-b); }
    Real operator*(Real b) const {
        double p = hi * b.hi;
        double err = std::fma(hi, b.hi, -p);
        return normalize(p, err + (hi * b.lo + lo * b.hi));
    }
    Real operator/(Real b) const {
        double q = hi / b.hi;
        Real residual = *this - b * q;
        return normalize(q, residual.hi / b.hi);
    }
};
Real square_root(Real a) {
    double x = std::sqrt(a.hi);
    return Real::normalize(x, (std::fma(-x, x, a.hi) + a.lo) / (2 * x));
}
constexpr double tolerance = 2e-26;
#else
using Real = double;
double square_root(double a) { return std::sqrt(a); }
constexpr double tolerance = 2e-19;
#endif

constexpr int order = 22;
constexpr int inputs = 4;
constexpr int outputs = 32;
#ifdef SAMPLES_ONLY
constexpr int gradients = 0;
#else
constexpr int gradients = inputs;
#endif

// Forward differentiation with respect to (a, b, u, v) on a fixed energy level.
struct Jet {
    Real value;
    Real grad[inputs]{};

    Jet(double x = 0) : value(x) {}
#ifdef COMPENSATED
    Jet(Real x) : value(x) {}
    Jet operator*(Real c) const {
        Jet result(value * c);
        for (int i = 0; i < gradients; ++i) result.grad[i] = grad[i] * c;
        return result;
    }
#endif

    Jet operator+(const Jet& b) const {
        Jet result(value + b.value);
        for (int i = 0; i < gradients; ++i) result.grad[i] = grad[i] + b.grad[i];
        return result;
    }

    Jet operator*(double c) const {
        Jet result(value * c);
        for (int i = 0; i < gradients; ++i) result.grad[i] = grad[i] * c;
        return result;
    }

    Jet operator-() const { return *this * -1.; }
    Jet operator-(const Jet& b) const { return *this + (-b); }

    Jet operator*(const Jet& b) const {
        Jet result(value * b.value);
        for (int i = 0; i < gradients; ++i)
            result.grad[i] = value * b.grad[i] + grad[i] * b.value;
        return result;
    }

    Jet inverse() const {
        Jet result(Real(1.) / value);
        for (int i = 0; i < gradients; ++i)
            result.grad[i] = -grad[i] * result.value * result.value;
        return result;
    }

    Jet root() const {
        Jet result(square_root(value));
        for (int i = 0; i < gradients; ++i) result.grad[i] = grad[i] / (result.value * 2);
        return result;
    }

    Jet operator/(const Jet& b) const { return *this * b.inverse(); }
};

using State = std::array<Jet, 8>;  // q1, q2, velocity1, velocity2 (x then y)
using Positions = std::array<Jet, 4>;

Jet dilation(const State& state) {
    Jet sum;
    for (int i = 0; i < 4; ++i)
        sum = sum + (state[i] * 2 + state[i ^ 2]) * state[i + 4];
    return sum;
}

// Pair 0: q2-q3, pair 1: q1-q3, pair 2: q2-q1.
template <typename Vector>
Jet separation(const Vector& q, int pair, int axis) {
    if (pair == 2) return q[axis + 2] - q[axis];
    return q[axis + 2 * pair] + q[axis + 2 - 2 * pair] * 2;
}

double distance2(const State& state, int pair) {
    double x = double(separation(state, pair, 0).value);
    double y = double(separation(state, pair, 1).value);
    return x * x + y * y;
}

double area(const State& state) {
    return double(state[0].value * state[3].value - state[1].value * state[2].value);
}

struct TaylorStep {
    Positions q[order + 2];
    Jet displacement[3][order][2];
    Jet square[3][order], weight[3][order], inv_square[3];

    // Compute the coefficient of r / |r|^3, in ascending order.
    void force(int pair, int k, Jet out[2]) {
        auto& r = displacement[pair];
        auto& a = square[pair];
        auto& b = weight[pair];
        for (int i = 0; i < 2; ++i) r[k][i] = separation(q[k], pair, i);

        Jet sum;
        for (int j = 0; 2 * j < k; ++j)
            sum = sum + r[j][0] * r[k-j][0] + r[j][1] * r[k-j][1];
        sum = sum * 2;
        if (k % 2 == 0)
            sum = sum + r[k/2][0] * r[k/2][0] + r[k/2][1] * r[k/2][1];
        a[k] = sum;

        if (k == 0) {
            inv_square[pair] = sum.inverse();
            b[0] = inv_square[pair] * inv_square[pair].root();
        } else {
            // A=|r|^2 and B=A^(-3/2) satisfy 2AB' + 3A'B = 0.
            Jet convolution;
            for (int j = 1; j <= k; ++j)
                convolution = convolution + a[j] * b[k-j] * (-2 * k - j);
            b[k] = convolution * inv_square[pair] * (Real(0.5) / k);
        }

        for (int j = 0; j <= k; ++j)
            for (int i = 0; i < 2; ++i) out[i] = out[i] + b[j] * r[k-j][i];
    }

    double build(const State& state) {
        for (int i = 0; i < 4; ++i) {
            q[0][i] = state[i];
            q[1][i] = state[i + 4];
        }
        for (int k = 0; k < order; ++k) {
            Jet f[3][2];
            for (int pair = 0; pair < 3; ++pair) force(pair, k, f[pair]);
            Real scale = Real(1.) / ((k + 1) * (k + 2));
            for (int i = 0; i < 2; ++i) {
                q[k+2][i] = (f[2][i] - f[1][i]) * scale;
                q[k+2][i+2] = (-f[2][i] - f[0][i]) * scale;
            }
        }
        double last = 0;
        for (int i = 0; i < 4; ++i) {
            last = std::max(last, std::abs(double(q[order][i].value)));
            last = std::max(last, (order + 1) * std::abs(double(q[order+1][i].value)));
        }
        // Step-size heuristic only. There is no validated truncation bound.
        return std::pow(tolerance / last, 1. / order);
    }

    State evaluate(Jet t) const {
        State state;
        for (int i = 0; i < 4; ++i) {
            Jet position = q[order+1][i], velocity;
            for (int j = order; j >= 0; --j) {
                velocity = velocity * t + position;
                position = position * t + q[j][i];
            }
            state[i] = position;
            state[i+4] = velocity;
        }
        return state;
    }
};

// Complex chart z=-3(q1+q2)/(2(q2-q1)) and its time derivative.
std::array<Jet, 4> chart(const State& s) {
    Jet x = s[2] - s[0], y = s[3] - s[1], u = s[6] - s[4], v = s[7] - s[5];
    Jet inv = (x*x + y*y).inverse();
    Jet a = (s[0]+s[2]) * -1.5, b = (s[1]+s[3]) * -1.5;
    Jet p = (a*x + b*y) * inv, q = (b*x - a*y) * inv;
    a = (s[4]+s[6]) * -1.5 - p*u + q*v;
    b = (s[5]+s[7]) * -1.5 - p*v - q*u;
    return {p, q, (a*x + b*y) * inv, (b*x - a*y) * inv};
}

bool section_time(const TaylorStep& step, double& h, State& end) {
    double lo = 0, hi = h;
    for (int j = 0; j < 60; ++j) {
        double mid = (lo + hi) / 2;
        if (double(dilation(step.evaluate(mid)).value) > 0) lo = mid;
        else hi = mid;
    }
#ifdef COMPENSATED
    // D' = 2K - U. This avoids subtracting nearly equal tangent columns
    // and also works for Fourier samples where no derivatives are needed.
    const State at = step.evaluate(lo);
    Real slope = 0;
    for (int j = 4; j < 8; ++j)
        slope = slope + (at[j].value * 2 + at[j ^ 2].value) * at[j].value;
    for (int pair = 0; pair < 3; ++pair) {
        const Real x = separation(at, pair, 0).value;
        const Real y = separation(at, pair, 1).value;
        slope = slope - Real(1) / square_root(x*x + y*y);
    }
    if (!(double(slope) < -1e-12)) return false;
    Jet time = Jet(lo) - dilation(at) * (Real(1) / slope);
#else
    // Differentiate the stopping time implicitly. Subtraction removes the
    // contribution of the first shooting variable from the seeded column.
    Jet time(lo);
    time.grad[0] = 1;
    Jet f = dilation(step.evaluate(lo));
    double slope = dilation(step.evaluate(time)).grad[0] - f.grad[0];
    if (!(slope < -1e-12)) return false;
    time = Jet(lo) - f * (1. / slope);
#endif
    if (!(double(time.value) > 0 && double(time.value) <= h)) return false;
    h = double(time.value);
    end = step.evaluate(time);
    return true;
}

// Locate a sampled sign change, labeling a collinearity by its middle body.
int crossing(const TaylorStep& step, double h, double initial_area) {
    double lo = 0, hi = h;
    for (int j = 0; j < 20; ++j) {
        double mid = (lo + hi) / 2;
        if (area(step.evaluate(mid)) * initial_area > 0) lo = mid;
        else hi = mid;
    }
    auto s = step.evaluate(lo);
    int longest = 0;
    for (int j = 1; j < 3; ++j)
        if (distance2(s, j) > distance2(s, longest)) longest = j;
    return longest + 1;
}

bool integrate(State s, double* out, double target, char* labels, int capacity,
               Positions* raw_chart = nullptr) {
    TaylorStep step;
    double t = 0, minimum = 100.;
    int word = 0, peaks = 0;
    const bool custom = target > 0;
    const double gate = custom ? 0.94 * target : 51;
    const double end = custom ? 1.10 * target : 95;
    for (int k = 0; k < (custom ? 4000 : 650); ++k) {
        double h = step.build(s);
        if (!(h > 1e-10 && h < (custom ? target : 50) && t < end)) return false;
        State next = step.evaluate(h);
        // Count the sampled maxima before the window only for the offset
        // diagnostic. The ordinary solver still checks only its time gate.
        const bool maximum = (raw_chart || t + h > gate) &&
                             double(dilation(s).value) > 0 && double(dilation(next).value) <= 0;
        if (raw_chart && maximum) ++peaks;
        bool arrived = t + h > gate && maximum;
        if (arrived) {
            double event = h;
            State stop;
            if (!section_time(step, event, stop)) return false;
            if (custom && t + event < gate) {
                arrived = false;
            } else {
                if (custom && t + event > end) return false;
                h = event;
                next = stop;
            }
        }
        for (int pair = 0; pair < 3; ++pair) {
            minimum = std::min(minimum, distance2(s, pair));
            minimum = std::min(minimum, distance2(next, pair));
        }
        if (area(s) * area(next) < 0) {
            int body = crossing(step, h, area(s));
            if (labels) {
                if (word >= capacity) return false;
                labels[word++] = static_cast<char>('0' + body);
            } else {
                if (word > 9999999) return false;
                word = 10 * word + body;
            }
        }
        s = next;
        t += h;
        if (arrived) {
            auto result = chart(s);
            if (raw_chart) *raw_chart = result;
            for (int i = 0; i < 4; ++i) {
                out[i] = double(result[i].value);
                for (int j = 0; j < inputs; ++j)
                    out[4 + 4*i + j] = double(result[i].grad[j]);
            }
            out[20] = t;
            out[21] = std::sqrt(minimum);
            out[22] = raw_chart ? peaks : word;
            out[23] = k + 1;
            for (int j = 0; j < 8; ++j) out[24+j] = double(s[j].value);
            return true;
        }
    }
    return false;
}

// Keep launch coordinates and energy at the precision of the flow. The
// centred diagnostic also reads the chart before its binary64 export.
int shoot(Real x, Real y, Real vx, Real vy, Real energy, bool symmetric, double target,
          double* out, char* labels, int capacity, Positions* raw = nullptr) {
    Jet a = x, b = y, u = vx, v = vy;
    const double middle = -double(x) - double(y);
    if (!(double(x) < middle && middle < double(y))) return 1;
    a.grad[0] = b.grad[1] = u.grad[2] = v.grad[3] = 1;
    Jet w = -(a*2+b)*v / (a+b*2);
    Jet potential = (b-a).inverse() + (-a*2-b).inverse() + (a+b*2).inverse();
    Jet radicand = (potential+Jet(energy))*4 - u*u*3 - (v*v+w*w+v*w)*4;
    if (!(double(radicand.value) > 0)) return 1;
    Jet speed = (radicand.root()-u) * .5;
    // At the symmetric seed the two initial velocities coincide exactly.
    // Preserve that identity before amplifying roundoff over a long flight.
    // The derivatives still belong to the fixed-energy velocity branch.
    if (symmetric) speed.value = u.value;
    if (!integrate({a,0,b,0,u,v,speed,w}, out, target, labels, capacity, raw)) return 2;
    if (labels) labels += capacity;
    if (!integrate({-b,0,-a,0,speed,w,u,v}, out+outputs, target, labels, capacity,
                   raw ? raw+1 : nullptr)) return 2;
    return 0;
}

}  // namespace

extern "C" int flights(int count, const double* x, double* y, double energy,
                       double target, char* labels, int capacity) {
    for (int i = 0; i < count; ++i, x += inputs, y += 2 * outputs) {
        const bool symmetric = target > 0 && x[0] == -1 && x[1] == 1 && x[2] > 0 &&
                               energy == 3 * (x[2]*x[2] + x[3]*x[3]) - 2.5;
        int status = shoot(x[0], x[1], x[2], x[3], energy, symmetric, target,
                           y, labels, capacity);
        if (status) return status;
        if (labels) labels += 2 * capacity;
    }
    return 0;
}
