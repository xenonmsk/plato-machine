// Numerical integration at selectable precision. Evolve all three bodies in
// Cartesian coordinates without shooting data or a return section. The Taylor
// truncation and mesh tests are estimates, not interval bounds.
#include <algorithm>
#include <array>
#include <cmath>
#include <gmpxx.h>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
using Z = mpz_class;
using State = std::array<Z, 12>;
using Planar = std::array<Z, 2>;
using Forces = std::array<Z, 6>;
int bits;
Z unit;
void check(bool good, const char *reason) {
  if (!good)
    throw std::runtime_error(reason);
}
void add_product(Z &sum, const Z &a, const Z &b) {
  mpz_addmul(sum.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
}
Z product(const Z &a, const Z &b) { return (a * b) >> bits; }
Z norm2(const Planar &a) { return (a[0] * a[0] + a[1] * a[1]) >> bits; }
Z root(const Z &a) {
  check(a > 0, "unresolved pair distance");
  return sqrt(Z(a << bits));
}
Z absolute(const Z &a) { return abs(a); }
double value(const Z &a) {
  long exponent;
  double mantissa = mpz_get_d_2exp(&exponent, a.get_mpz_t());
  return std::ldexp(mantissa, exponent - bits);
}

struct Pair {
  std::vector<Planar> dr;
  std::vector<Z> square, power;
  Z reciprocal;
  explicit Pair(int order) : dr(order), square(order), power(order) {}
  void accumulate(int k, int i, int j, const Forces &q, Forces &acceleration) {
    for (int a = 0; a < 2; ++a)
      dr[k][a] = q[j + a] - q[i + a];
    Z s;
    for (int r = 0; 2 * r < k; ++r)
      for (int a = 0; a < 2; ++a)
        add_product(s, dr[r][a], dr[k - r][a]);
    s <<= 1;
    if ((k & 1) == 0)
      for (int a = 0; a < 2; ++a)
        add_product(s, dr[k / 2][a], dr[k / 2][a]);
    square[k] = s >> bits;
    if (k == 0) {
      check(square[0] > 0, "unresolved pair distance");
      reciprocal = (unit << bits) / square[0];
      power[0] = (reciprocal << bits) / root(square[0]);
    } else {
      Z t, term;
      // 2 A B' + 3 A' B = 0 with B the inverse cube of separation.
      for (int r = 1; r <= k; ++r) {
        term = square[r] * (2 * k + r);
        add_product(t, term, power[k - r]);
      }
      power[k] = -product(t >> bits, reciprocal) / (2 * k);
    }
    for (int a = 0; a < 2; ++a) {
      Z t;
      for (int r = 0; r <= k; ++r)
        add_product(t, dr[r][a], power[k - r]);
      t >>= bits;
      acceleration[i + a] += t;
      acceleration[j + a] -= t;
    }
  }
};

struct Step {
  int order;
  std::array<Pair, 3> pairs;
  std::vector<Forces> q;
  explicit Step(int n) : order(n), pairs{Pair(n), Pair(n), Pair(n)}, q(n + 2) {}
  // Work in tau=t/h. Retry with a smaller h when the final four
  // increments have insufficient absolute decay.
  bool attempt(const State &initial, const Z &h, State &y) {
    y = initial;
    for (int a = 0; a < 6; ++a) {
      q[0][a] = initial[a];
      q[1][a] = product(h, initial[a + 6]);
    }
    Z last;
    for (int k = 0; k < order; ++k) {
      Forces force{};
      for (int i = 0; i < 3; ++i)
        pairs[i].accumulate(k, 2 * i, 2 * ((i + 1) % 3), q[k], force);
      for (int a = 0; a < 6; ++a) {
        Z v = product(h, force[a]) / (k + 1);
        q[k + 2][a] = product(h, v) / (k + 2);
        y[a] += q[k + 1][a];
        y[6 + a] += v;
        if (k >= order - 4)
          last = std::max({last, absolute(q[k + 1][a]), absolute(v)});
        if (mpz_sizeinbase(y[6 + a].get_mpz_t(), 2) >
            static_cast<size_t>(bits + 100))
          return false;
      }
    }
    return last < (Z(1) << 40);
  }
};
struct Metrics {
  Z energy, angular, minimum, energy_error, angular_error, momentum_error;
  int count = 0;
  double observe(const State &y) {
    Z kinetic, potential, spin;
    Planar momentum{};
    double dt = 1e10;
    for (int i = 0; i < 3; ++i) {
      int a = 2 * i, b = (a + 2) % 6;
      Planar u = {y[a] - y[b], y[a + 1] - y[b + 1]};
      Planar w = {y[a + 6] - y[b + 6], y[a + 7] - y[b + 7]};
      Z d = root(norm2(u));
      if (!minimum || d < minimum)
        minimum = d;
      potential += (unit << bits) / d;
      for (int j = 0; j < 2; ++j) {
        momentum[j] += y[a + j + 6];
        add_product(kinetic, y[a + j + 6], y[a + j + 6]);
      }
      spin += y[a] * y[a + 7] - y[a + 1] * y[a + 6];
      double r = value(d), speed = std::sqrt(value(norm2(w)));
      dt = std::min(dt, std::sqrt(r * r * r / 2));
      if (speed > 0)
        dt = std::min(dt, r / speed);
    }
    Z e = (kinetic >> (bits + 1)) - potential;
    spin >>= bits;
    if (count == 0) {
      energy = e;
      angular = spin;
    }
    ++count;
    energy_error = std::max(energy_error, absolute(energy - e));
    angular_error = std::max(angular_error, absolute(angular - spin));
    momentum_error = std::max(
        {momentum_error, absolute(momentum[0]), absolute(momentum[1])});
    return dt;
  }
};

void run() {
  int order, limit, parts;
  double factor;
  Z duration;
  std::cin >> bits >> order >> factor >> limit >> parts >> duration;
  check(std::cin.good() && bits >= 96 && bits <= 1600 && order >= 16 &&
            order <= 512 && factor > 0 && factor < 0.5 && limit > 0 &&
            limit <= 200000 && parts >= 1 && parts <= 120 && duration > 0,
        "invalid precision or duration");
  unit = Z(1) << bits;
  Step step(order);
  State s, next;
  for (auto &a : s)
    std::cin >> a;
  check(std::cin.good(), "invalid Cartesian state");
  Metrics metrics;
  Z time;
  for (int part = 1; part <= parts; ++part) {
    Z stop = duration * part / parts;
    check(stop > time, "time grid too coarse");
    while (time < stop) {
      double dt = metrics.observe(s) * factor;
      check(std::isfinite(dt) && dt > 0 && metrics.count <= limit,
            "step or work limit");
      int exponent;
      double m = std::frexp(dt, &exponent);
      check(bits + exponent > 53, "precision insufficient at close approach");
      Z h = Z(std::ldexp(m, 53)) << (bits + exponent - 53);
      if (h > stop - time)
        h = stop - time;
      int attempts = 0;
      while (!step.attempt(s, h, next)) {
        h >>= 1;
        check(h > 0 && ++attempts <= 12, "unresolved Taylor tail");
      }
      time += h;
      s.swap(next);
    }
    for (const auto &a : s)
      std::cout << a << " ";
    std::cout << "\n";
  }
  metrics.observe(s);
  std::cout << metrics.count - 1 << " " << metrics.minimum << " "
            << metrics.energy << " " << metrics.energy_error << " "
            << metrics.angular_error << " " << metrics.momentum_error << "\n";
}
} // namespace
int main() {
  try {
    run();
    return 0;
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 2;
  }
}
