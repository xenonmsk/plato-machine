// Numerical Cartesian cross-check by extrapolating smoothed modified midpoint
// steps. No shooting engine, reference table, variational data or interval
// arithmetic. Plato machine (by Konstantin Maltsev). AI assistance by Astra 6.2
// / Astra 6.3 / Sol 6.2.
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
namespace {
struct Pair {
  double a, b;
  Pair(double hi = 0, double lo = 0) : a(hi), b(lo) {}
  static Pair combine(double hi, double lo) {
    const double s = hi + lo, d = s - hi;
    return {s, (hi - (s - d)) + (lo - d)};
  }
  Pair operator-() const { return {-a, -b}; }
  Pair operator+(Pair x) const {
    auto sum = combine(a, x.a);
    return combine(sum.a, sum.b + (b + x.b));
  }
  Pair operator-(Pair x) const { return *this + (-x); }
  Pair operator*(Pair x) const {
    double p = a * x.a;
    return combine(p, std::fma(a, x.a, -p) + (a * x.b + x.a * b));
  }
  Pair operator/(Pair x) const {
    double q = a / x.a;
    Pair r = *this - x * q;
    return combine(q, r.a / x.a);
  }
  Pair sqrt() const {
    double y = std::sqrt(a);
    return combine(y, (std::fma(-y, y, a) + b) / (2 * y));
  }
};
using S = std::array<Pair, 12>;
using F = std::array<Pair, 6>;
constexpr int levels = 9;
struct Monitor {
  double clearance = std::numeric_limits<double>::infinity();
  double energy = 0, spin = 0, drift = 0;
  int steps = 0, cost = 0, crossings = 0;
};
Pair square(Pair x) { return x * x; }
Pair area(const S &y) {
  return (y[2] - y[0]) * (y[5] - y[1]) - (y[3] - y[1]) * (y[4] - y[0]);
}
F force(const S &y) {
  F out{};
  for (int i = 0; i < 3; ++i) {
    int j = 2 * i, k = 2 * ((i + 1) % 3);
    Pair x = y[k] - y[j], z = y[k + 1] - y[j + 1];
    Pair r = square(x) + square(z), inv = Pair(1) / (r * r.sqrt());
    Pair u = x * inv, v = z * inv;
    out[j] = out[j] + u;
    out[j + 1] = out[j + 1] + v;
    out[k] = out[k] - u;
    out[k + 1] = out[k + 1] - v;
  }
  return out;
}
S update(const S &base, const S &y, Pair h, const F &a) {
  S out;
  for (int i = 0; i < 6; ++i) {
    out[i] = base[i] + h * y[6 + i];
    out[6 + i] = base[6 + i] + h * a[i];
  }
  return out;
}
double scale(const S &y, Monitor &monitor, Pair expected, int &middle) {
  Pair energy, spin;
  double tau = 1e100, longest = 0;
  for (int i = 0; i < 3; ++i) {
    int j = 2 * i, k = 2 * ((i + 1) % 3);
    Pair x = y[k] - y[j], z = y[k + 1] - y[j + 1];
    Pair r = (square(x) + square(z)).sqrt();
    if (!(r.a > 1e-11) || !std::isfinite(r.a))
      return -1;
    double speed = std::hypot((y[k + 6] - y[j + 6]).a, (y[k + 7] - y[j + 7]).a);
    double close = std::sqrt(.5 * r.a * r.a * r.a);
    tau = std::min(tau, speed > 0 ? std::min(close, r.a / speed) : close);
    monitor.clearance = std::min(monitor.clearance, r.a);
    if (r.a > longest) {
      longest = r.a;
      middle = (i + 2) % 3 + 1;
    }
    energy = energy + (square(y[j + 6]) + square(y[j + 7])) * .5 - Pair(1) / r;
    spin = spin + y[j] * y[j + 7] - y[j + 1] * y[j + 6];
  }
  monitor.energy = std::max(monitor.energy, std::abs((energy - expected).a));
  monitor.spin = std::max(monitor.spin, std::abs(spin.a));
  for (int i = 0; i < 12; ++i)
    if (!std::isfinite(y[i].a))
      return -1;
  for (int i = 0; i < 12; i += 6) {
    for (int k = i; k < i + 2; ++k)
      monitor.drift =
          std::max(monitor.drift, std::abs((y[k] + y[k + 2] + y[k + 4]).a));
  }
  return tau;
}
bool step(S &y, Pair h, Monitor &m, double tolerance) {
  S table[levels]{};
  const auto a0 = force(y);
  for (int r = 0; r < levels; ++r) {
    const int n = 2 * (r + 1);
    const Pair dt = h / n;
    S pre = y, z = update(y, y, dt, a0);
    for (int j = 1; j < n; ++j) {
      auto next = update(pre, z, dt * 2, force(z));
      pre = z;
      z = next;
    }
    auto value = update(pre, z, dt, force(z));
    m.cost += n;
    for (int i = 0; i < 12; ++i)
      value[i] = (value[i] + z[i]) * .5;
    S older{};
    for (int col = 0; col < r; ++col) {
      int k = 2 * (r - col);
      Pair coeff = Pair(k * k) / (n * n - k * k);
      older = table[col];
      table[col] = value;
      for (int i = 0; i < 12; ++i)
        value[i] = value[i] + (value[i] - older[i]) * coeff;
    }
    table[r] = value;
    if (r >= 6) {
      double err = 0;
      for (int i = 0; i < 12; ++i) {
        double d =
            std::abs((value[i] - older[i]).a) / (1 + std::abs(value[i].a));
        if (!std::isfinite(d))
          return false;
        err = std::max(err, d);
      }
      if (err < tolerance) {
        y = value;
        return true;
      }
    }
  }
  return false;
}
} // namespace

// Export the elapsed time, positions and velocities at every accepted state.
// The caller provides a buffer with 13 columns for each row of a flight.
extern "C" int sample_leg(const double *data, double factor, double tolerance,
                          double *output, char *word, double *samples, int capacity) {
  if (capacity < 1 || !(factor > 0 && tolerance > 0)) return 5;
  S y{};
  for (int i = 0; i < 12; ++i)
    y[i] = Pair(data[2 * i], data[2 * i + 1]);
  Pair remain(data[24], data[25]), energy(data[26], data[27]);
  Monitor monitor;
  int middle = 0;
  double tau = scale(y, monitor, energy, middle), sign = 0;
  auto capture = [&]() {
    *samples++ = data[24] - remain.a;
    for (int j = 0; j < 12; ++j)
      *samples++ = y[j].a;
  };
  capture();
  while (remain.a > 0) {
    if (monitor.steps >= 24000 || monitor.steps + 1 >= capacity || !(tau > 0))
      return 1;
    Pair h = std::min(remain.a, tau * factor);
    if (h.a == remain.a) h = remain;
    int retries = 0;
    while (!step(y, h, monitor, tolerance)) {
      h = h * .5;
      if (++retries > 8) return 2;
    }
    ++monitor.steps;
    remain = remain - h;
    tau = scale(y, monitor, energy, middle);
    double now = area(y).a;
    if (sign * now < 0) {
      if (monitor.crossings >= 250) return 3;
      word[monitor.crossings++] = char('0' + middle);
    }
    sign = now;
    capture();
  }
  if (!(tau > 0)) return 4;
  for (int i = 0; i < 12; ++i)
    output[i] = y[i].a;
  output[12] = monitor.clearance;
  output[13] = monitor.energy;
  output[14] = monitor.spin;
  output[15] = monitor.drift;
  output[16] = monitor.steps;
  output[17] = monitor.cost;
  return 0;
}
