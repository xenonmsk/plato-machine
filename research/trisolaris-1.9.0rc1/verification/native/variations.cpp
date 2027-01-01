// Fixed-time flow and tangent map for symmetric Euler initial conditions.
// This is a numerical Taylor solver, independent of the interval enclosures.
#include <algorithm>
#include <array>
#include <cmath>
#include <gmpxx.h>
#include <iostream>
#include <stdexcept>
#include <vector>

namespace {
using Z = mpz_class;
template <int C> using Vec = std::array<std::array<Z, C>, 4>;
int bits;
Z unit;
void require(bool condition, const char *error) {
  if (!condition)
    throw std::runtime_error(error);
}
void add(Z &sum, const Z &a, const Z &b) {
  mpz_addmul(sum.get_mpz_t(), a.get_mpz_t(), b.get_mpz_t());
}
Z mul(const Z &a, const Z &b) { return (a * b) >> bits; }
double value(const Z &a) {
  long exponent;
  double mantissa = mpz_get_d_2exp(&exponent, a.get_mpz_t());
  return std::ldexp(mantissa, exponent - bits);
}
template <int C> struct State {
  Vec<C> q, v;
};
template <class Q> Z difference(const Q &q, int pair, int axis, int j) {
  if (pair == 2)
    return q[axis + 2][j] - q[axis][j];
  return q[axis + 2 * pair][j] + 2 * q[axis + 2 - 2 * pair][j];
}

// A = r.r, B = A^(-3/2), C5 = A^(-5/2).
// For all tangent columns reuse K = B I - 3 C5 rr^T. Its trace is -B.
template <int C> struct Pair {
  struct Term {
    std::array<std::array<Z, C>, 2> r;
    Z A, B, C5, xx, xy, kxx, kxy, kyy;
    std::array<Z, C - 1> rs;
  };
  int index;
  Z reciprocal;
  std::vector<Term> series;
  Pair(int p, int order) : index(p), series(order) {}
  void accumulate(Vec<C> &f, const Vec<C> &q, int k) {
    auto &t = series[k];
    for (int a = 0; a < 2; ++a)
      for (int c = 0; c < C; ++c)
        t.r[a][c] = difference(q, index, a, c);
    Z xx, yy, xy;
    for (int j = 0; 2 * j < k; ++j) {
      const auto &l = series[j].r;
      const auto &r = series[k - j].r;
      add(xx, l[0][0], r[0][0]);
      add(yy, l[1][0], r[1][0]);
    }
    xx <<= 1;
    yy <<= 1;
    if ((k & 1) == 0) {
      const auto &m = series[k / 2].r;
      add(xx, m[0][0], m[0][0]);
      add(yy, m[1][0], m[1][0]);
    }
    if constexpr (C > 1)
      for (int j = 0; j <= k; ++j)
        add(xy, series[j].r[0][0], series[k - j].r[1][0]);
    t.A = (xx + yy) >> bits;
    if (k == 0) {
      require(t.A > 0, "unresolved distance");
      reciprocal = (unit << bits) / t.A;
      Z length = sqrt(Z(t.A << bits));
      t.B = (reciprocal << bits) / length;
      if constexpr (C > 1)
        t.C5 = mul(t.B, reciprocal);
    } else {
      Z b, c5, temp;
      for (int j = 1; j <= k; ++j) {
        const auto &a = series[j].A;
        const auto &r = series[k - j];
        temp = a * (-2 * k - j);
        add(b, temp, r.B);
        if constexpr (C > 1) {
          temp = a * (-2 * k - 3 * j);
          add(c5, temp, r.C5);
        }
      }
      t.B = mul(b >> bits, reciprocal) / (2 * k);
      if constexpr (C > 1)
        t.C5 = mul(c5 >> bits, reciprocal) / (2 * k);
    }
    if constexpr (C > 1) {
      t.xx = xx >> bits;
      t.xy = xy >> bits;
      Z a, b;
      for (int j = 0; j <= k; ++j) {
        add(a, series[j].C5, series[k - j].xx);
        add(b, series[j].C5, series[k - j].xy);
      }
      t.kxx = t.B - 3 * (a >> bits);
      t.kxy = -3 * (b >> bits);
      t.kyy = -t.B - t.kxx;
      // Store diagonal differences from Kxy, without rounding.
      t.kxx -= t.kxy;
      t.kyy -= t.kxy;
      for (int c = 1; c < C; ++c)
        t.rs[c - 1] = t.r[0][c] + t.r[1][c];
    }
    std::array<Z, C> x{}, y{};
    std::array<Z, C - 1> cross{};
    for (int j = 0; j <= k; ++j) {
      const auto &l = series[j];
      const auto &r = series[k - j].r;
      add(x[0], l.B, r[0][0]);
      add(y[0], l.B, r[1][0]);
      for (int c = 1; c < C; ++c) {
        add(x[c], l.kxx, r[0][c]);
        add(y[c], l.kyy, r[1][c]);
        add(cross[c - 1], l.kxy, series[k - j].rs[c - 1]);
      }
    }
    // Recombine BEFORE the original floor, preserving signed carries.
    for (int c = 1; c < C; ++c) {
      x[c] += cross[c - 1];
      y[c] += cross[c - 1];
    }
    for (int c = 0; c < C; ++c) {
      x[c] >>= bits;
      y[c] >>= bits;
      if (index == 2) {
        f[0][c] += x[c];
        f[1][c] += y[c];
      }
      if (index == 1) {
        f[0][c] -= x[c];
        f[1][c] -= y[c];
      }
      if (index != 1) {
        f[2][c] -= x[c];
        f[3][c] -= y[c];
      }
    }
  }
};

template <int C> struct Step {
  std::array<Pair<C>, 3> pairs;
  int order;
  Step(int n) : pairs{Pair<C>(0, n), Pair<C>(1, n), Pair<C>(2, n)}, order(n) {}
  bool compute(const State<C> &start, State<C> &out, const Z &h) {
    Vec<C> cur = start.q, next{};
    for (int i = 0; i < 4; i++)
      for (int c = 0; c < C; c++)
        next[i][c] = mul(h, start.v[i][c]);
    out = start;
    for (int k = 0; k < order; ++k) {
      Vec<C> sum{};
      for (auto &p : pairs)
        p.accumulate(sum, cur, k);
      for (int i = 0; i < 4; i++)
        for (int c = 0; c < C; c++) {
          Z v = mul(sum[i][c], h) / (k + 1);
          if (k >= order - 3 &&
              (mpz_sizeinbase(next[i][c].get_mpz_t(), 2) > 64 ||
               mpz_sizeinbase(v.get_mpz_t(), 2) > 64))
            return false;
          out.q[i][c] += next[i][c];
          out.v[i][c] += v;
          next[i][c].swap(cur[i][c]);
          next[i][c] = mul(v, h) / (k + 2);
          if (mpz_sizeinbase(out.v[i][c].get_mpz_t(), 2) >
              static_cast<unsigned>(bits + 170))
            return false;
        }
    }
    return true;
  }
};

template <int C> void solve(int n, int cap, double factor, Z u, Z v, Z end) {
  State<C> s{}, next;
  s.q[0][0] = -unit;
  s.q[2][0] = unit;
  s.v[0][0] = s.v[2][0] = u;
  s.v[1][0] = s.v[3][0] = v;
  if constexpr (C == 3)
    for (int i = 0; i < 4; i++)
      s.v[i][1 + i % 2] = unit;
  if constexpr (C == 9)
    for (int i = 0; i < 4; i++) {
      s.q[i][1 + i] = unit;
      s.v[i][5 + i] = unit;
    }
  Z t;
  int steps = 0;
  Step<C> step(n);
  double minimum = 1;
  std::string labels;
  int sign = 0;
  while (t < end) {
    require(++steps <= cap, "step budget");
    double dt = 1e10;
    for (int i = 0; i < 3; i++) {
      double r = std::hypot(value(difference(s.q, i, 0, 0)),
                            value(difference(s.q, i, 1, 0)));
      double speed = std::hypot(value(difference(s.v, i, 0, 0)),
                                value(difference(s.v, i, 1, 0)));
      minimum = std::min(minimum, r);
      dt = std::min(dt, std::sqrt(r * r * r / 2));
      if (speed > 0)
        dt = std::min(dt, r / speed);
    }
    require(dt > 0 && std::isfinite(dt), "bad step");
    int e;
    double m = std::frexp(dt * factor, &e);
    require(bits + e > 53, "arithmetic resolution");
    Z h = Z(std::ldexp(m, 53)) << (bits + e - 53);
    if (t + h > end)
      h = end - t;
    int retries = 0;
    while (!step.compute(s, next, h)) {
      h >>= 1;
      require(h > 0 && ++retries <= 12, "Taylor tail unresolved");
    }
    // Numerical orientation samples. A crossing can still be missed.
    Z a = next.q[0][0] * next.q[3][0] - next.q[1][0] * next.q[2][0];
    int after = mpz_sgn(a.get_mpz_t());
    if (sign && after && after != sign) {
      double lengths[3];
      for (int i = 0; i < 3; ++i) {
        lengths[i] = std::hypot(value(difference(next.q, i, 0, 0)),
                                value(difference(next.q, i, 1, 0)));
      }
      labels += char('1' + (std::max_element(lengths, lengths + 3) - lengths));
    }
    if (after)
      sign = after;
    t += h;
    std::swap(s, next);
  }
  std::cout.precision(17);
  std::cout << steps << " " << minimum << " 0" << labels << "\n";
  for (auto vec : {&s.q, &s.v})
    for (auto &row : *vec) {
      for (auto &x : row)
        std::cout << x << " ";
      std::cout << "\n";
    }
}

void run() {
  int columns, n, cap;
  double factor;
  Z u, v, t;
  std::cin >> columns >> bits >> n >> cap >> factor >> u >> v >> t;
  require(std::cin.good() && bits >= 128 && bits <= 1600 && n > 15 &&
              n <= 512 && cap > 0 && cap <= 200000 && factor > 0 &&
              factor < 0.5 && t > 0,
          "invalid arguments");
  unit = Z(1) << bits;
  if (columns == 1)
    solve<1>(n, cap, factor, u, v, t);
  else if (columns == 3)
    solve<3>(n, cap, factor, u, v, t);
  else if (columns == 9)
    solve<9>(n, cap, factor, u, v, t);
  else
    throw std::runtime_error("unsupported dimension");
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
