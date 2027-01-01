// Shared fixed-point Taylor integrator for the two velocity-grid experiments.
// Numerical arithmetic only. The reference coordinates are the first two
// labelled bodies. The third is reconstructed from the zero centre of mass.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdlib>
#include <gmpxx.h>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using namespace std;
using Z = mpz_class;
constexpr int P = FRACTION;
constexpr int B = P + HEADROOM;
constexpr int N = DEGREE;
using X = _BitInt(B);
using W = _BitInt(2 * B);
constexpr X S = X(1) << P;
constexpr X limit = X(1) << (B - 9);
static_assert(GMP_NUMB_BITS == 64 && sizeof(long) == 8 && P % 64 == 0 &&
              B % 64 == 0);
static_assert(N <= 192);
const Z unit = Z(1) << P;
struct Stop {
  const char *reason;
};
X absx(X x) { return x < 0 ? -x : x; }
inline X narrow(W a) {
  if (a >= limit || a <= -W(limit))
    throw Stop{"capacity"};
  return X(a);
}
Z big(X a) {
  unsigned long words[B / 64];
  X t = absx(a);
  for (auto &w : words) {
    w = (unsigned long)t;
    t >>= 64;
  }
  Z z;
  mpz_import(z.get_mpz_t(), B / 64, -1, 8, 0, 0, words);
  return a < 0 ? -z : z;
}
X small(const Z &a) {
  if (mpz_sizeinbase(a.get_mpz_t(), 2) > B - 9)
    throw Stop{"capacity"};
  X z = 0;
  for (int i = B / 64 - 1; i >= 0; --i)
    z = (z << 64) + mpz_getlimbn(a.get_mpz_t(), i);
  return a < 0 ? -z : z;
}
double real(X a) { return ldexp(big(a).get_d(), -P); }
X grid(double a) {
  int e = 0;
  if (!(a > 0 && isfinite(a)))
    throw Stop{"bad_step"};
  double m = frexp(a, &e);
  if (e + P < 53 || e + P > B - 10)
    throw Stop{"bad_step"};
  return X(long(ldexp(m, 53))) << (e + P - 53);
}
inline X times(X x, X y) { return narrow((W(x) * y) >> P); }
inline X divide(X a, int n) {
  static const auto reciprocals = []() {
    array<X, 2 * N + 4> out{};
    for (int i = 1; i <= 2 * N + 3; i++)
      out[i] = small(unit / i);
    return out;
  }();
  return times(a, reciprocals[n]);
}
inline X inv(X x) {
  if (x <= 0)
    throw Stop{"distance"};
  return small((unit * unit) / big(x));
}
template <int D> struct V {
  X x[D]{};
  V() = default;
  V(X c) { x[0] = c; }
  V operator+(const V &b) const {
    V a;
    for (int i = 0; i < D; i++)
      a.x[i] = narrow(W(x[i]) + b.x[i]);
    return a;
  }
  V operator-(const V &b) const {
    V a;
    for (int i = 0; i < D; i++)
      a.x[i] = narrow(W(x[i]) - b.x[i]);
    return a;
  }
  V operator-() const {
    V a;
    for (int i = 0; i < D; i++)
      a.x[i] = -x[i];
    return a;
  }
  V scale(X h, int divisor = 1) const {
    V a;
    // Most step sizes are binary64 values. Retain every significant bit
    // when a 100-bit integer times 2^-84 represents the factor exactly.
    // A clipped final step or very small step may require the full product.
    constexpr int drop = P - 84;
    const X sig = h >> drop;
    if (h > 0 && h == (sig << drop) && sig < (X(1) << 100)) {
      using M = _BitInt(B + 128);
      for (int i = 0; i < D; i++)
        a.x[i] = divide(narrow((M(x[i]) * M(sig)) >> 84), divisor);
    } else {
      for (int i = 0; i < D; i++)
        a.x[i] = divide(times(x[i], h), divisor);
    }
    return a;
  }
  V operator*(const V &b) const {
    V a(times(x[0], b.x[0]));
    for (int i = 1; i < D; i++)
      a.x[i] = narrow((W(x[0]) * b.x[i] + W(x[i]) * b.x[0]) >> P);
    return a;
  }
};
template <int D> struct Sum {
  W w[D]{};
  void add(const V<D> &a, const V<D> &b, int m = 1) {
    w[0] += W(a.x[0]) * b.x[0] * m;
    for (int i = 1; i < D; i++) {
      w[i] += (W(a.x[i]) * b.x[0] + W(a.x[0]) * b.x[i]) * m;
    }
  }
  V<D> value() {
    V<D> v;
    for (int i = 0; i < D; i++)
      v.x[i] = narrow(w[i] >> P);
    return v;
  }
};

#include "high.hpp"
template <int D> using State = array<V<D>, 8>;
template <int D> struct Taylor {
  using R = V<D>;
  R q[N + 2][4];
  struct Series {
    R d[N][2], a[N], b[N], inva;
    SplitCoefficient<D> ds[N][2], as[N], bs[N];
    bool exact = false;
  } series[3];
  template <int C, int digits = limbs> void piece(int k, int pair, R *f) {
    auto &[d, a, b, inva, ds, as, bs, exact] = series[pair];
    for (int i = 0; i < 2; i++) {
      if (pair == 2)
        d[k][i] = q[k][i + 2] - q[k][i];
      else {
        auto z = q[k][i + 2 - 2 * pair];
        d[k][i] = q[k][i + 2 * pair] + z + z;
      }
    }
    if (!exact)
      exact = !ds[k][0].load(d[k][0], k) || !ds[k][1].load(d[k][1], k);
    bool ok = false;
    if (!exact) {
      HighProduct<D, C, digits> partial;
      for (int j = 0; j * 2 <= k; j++)
        for (int i = 0; i < 2; i++)
          partial.add(ds[j][i], ds[k - j][i], j * 2 == k ? 1 : 2);
      ok = partial.value(a[k], k);
    }
    if (!ok) {
      Sum<D> ss;
      for (int j = 0; j * 2 <= k; j++) {
        int m = j * 2 == k ? 1 : 2;
        for (int i = 0; i < 2; i++)
          ss.add(d[j][i], d[k - j][i], m);
      }
      a[k] = ss.value();
    }
    if (!exact)
      exact = !as[k].load(a[k], k);
    if (k == 0) {
      X z = inv(a[0].x[0]);
      inva = R(z);
      X r = small(sqrt(Z(big(a[0].x[0]) * unit)));
      b[0] = R(times(z, inv(r)));
      for (int j = 1; j < D; j++) {
        X rel = times(a[0].x[j], z);
        inva.x[j] = -times(rel, z);
        b[0].x[j] = narrow((-3 * W(rel) * b[0].x[0]) >> (P + 1));
      }
    } else {
      R u;
      ok = false;
      if (!exact) {
        HighProduct<D, C, digits> partial;
        for (int j = 1; j <= k; j++)
          partial.add(as[j], bs[k - j], -2 * k - j);
        ok = partial.value(u, k);
      }
      if (!ok) {
        Sum<D> s;
        for (int j = 1; j <= k; j++)
          s.add(a[j], b[k - j], -2 * k - j);
        u = s.value();
      }
      b[k] = u * inva;
      for (int j = 0; j < D; j++)
        b[k].x[j] = divide(b[k].x[j], 2 * k);
    }
    if (!exact)
      exact = !bs[k].load(b[k], k);
    for (int i = 0; i < 2; i++) {
      if (!exact) {
        HighProduct<D, C, digits> partial;
        for (int j = 0; j <= k; j++)
          partial.add(bs[j], ds[k - j][i]);
        if (partial.value(f[i], k))
          continue;
      }
      Sum<D> s;
      for (int j = 0; j <= k; j++)
        s.add(b[j], d[k - j][i]);
      f[i] = s.value();
    }
  }
  void force(int k, int pair, R *f) {
    if (!k)
      series[pair].exact = false;
#ifdef REFERENCE_FLOW
    series[pair].exact = true;
    return piece<0>(k, pair, f);
#else
    if constexpr (P == 128) {
      switch ((P + 3 * k - 35) / K - 1) {
      case 0:
        return piece<0>(k, pair, f);
      case 1:
        return piece<1>(k, pair, f);
      case 2:
        return piece<2>(k, pair, f);
      case 3:
        return piece<3>(k, pair, f);
      default:
        throw Stop{"internal_shift"};
      }
    } else {
      if (k >= 28) {
        switch ((P + 3 * k - 30 - 88) / K) {
        case 4:
          return piece<4, 5>(k, pair, f);
        case 5:
          return piece<5, 5>(k, pair, f);
        case 6:
          return piece<6, 5>(k, pair, f);
        case 7:
          return piece<7, 5>(k, pair, f);
        default:
          throw Stop{"internal_shift"};
        }
      }
      switch ((P + 3 * k - 88) / K) {
      case 3:
        return piece<3>(k, pair, f);
      case 4:
        return piece<4>(k, pair, f);
      default:
        throw Stop{"internal_shift"};
      }
    }
#endif
  }
  R v[N + 1][4];
  State<D> build(const State<D> &state, X h) {
    State<D> next = state;
    for (int i = 0; i < 4; i++) {
      q[0][i] = state[i];
      v[0][i] = state[i + 4];
      q[1][i] = v[0][i].scale(h);
    }
    for (int k = 0; k < N; k++) {
      R f[3][2];
      for (int j = 0; j < 3; j++)
        force(k, j, f[j]);
      for (int i = 0; i < 4; i++) {
        R z = i < 2 ? f[2][i] - f[1][i] : -f[2][i - 2] - f[0][i - 2];
        v[k + 1][i] = z.scale(h, k + 1);
        q[k + 2][i] = v[k + 1][i].scale(h, k + 2);
        next[i] = next[i] + q[k + 1][i];
        next[i + 4] = next[i + 4] + v[k + 1][i];
      }
    }
    return next;
  }
  State<D> at(double f) const {
    X t = grid(f);
    State<D> s;
    for (int i = 0; i < 4; i++) {
      R x = q[N][i], y = v[N][i];
      for (int k = N - 1; k >= 0; k--) {
        x = q[k][i] + x.scale(t);
        y = v[k][i] + y.scale(t);
      }
      s[i] = x;
      s[i + 4] = y;
    }
    return s;
  }
};
struct Point {
  double s[8], acc[4]{}, r = 1e40, step = 1e40;
  void finish() {
    for (int i = 0; i < 3; i++) {
      int a = i, b = (i + 1) % 3;
      auto delta = [&](int k) {
        double v[3] = {s[k], s[k + 2], -s[k] - s[k + 2]};
        return v[b] - v[a];
      };
      double x = delta(0), y = delta(1), u = delta(4), v = delta(5);
      double d = sqrt(x * x + y * y), norm = sqrt(u * u + v * v);
      r = min(r, d);
      step = min(step, sqrt(d * d * d / 2));
      if (norm > 0)
        step = min(step, d / norm);
      double g = 1 / (d * d * d);
      if (a < 2) {
        acc[2 * a] += x * g;
        acc[2 * a + 1] += y * g;
      }
      if (b < 2) {
        acc[2 * b] -= x * g;
        acc[2 * b + 1] -= y * g;
      }
    }
  }
  static double dot(const double *a, const double *b) {
    double out = 0;
    for (int i = 0; i < 4; i++)
      out += (2 * a[i] + a[i ^ 2]) * b[i];
    return out;
  }
  double speed() const { return sqrt(max(0., dot(s + 4, s + 4))); }
  double event(bool triso) const {
    return triso ? dot(s, s + 4) : -dot(acc, s + 4);
  }
};
template <int D> Point point(const State<D> &state) {
  Point p;
  for (int i = 0; i < 8; i++)
    p.s[i] = real(state[i].x[0]);
  p.finish();
  return p;
}
// Both search methods use the same dense output and bisection precision.
template <int D> double locate(const Taylor<D> &t, bool triso, double left) {
  double q[N + 1][8];
  for (int k = 0; k <= N; k++)
    for (int i = 0; i < 4; i++) {
      q[k][i] = real(t.q[k][i].x[0]);
      q[k][i + 4] = real(t.v[k][i].x[0]);
    }
  double hi = 1;
  for (int k = 0; k < 48; k++) {
    double m = (hi + left) * 0.5;
    Point p;
    copy(q[N], q[N] + 8, p.s);
    for (int n = N - 1; n >= 0; n--)
      for (int i = 0; i < 8; i++)
        p.s[i] = p.s[i] * m + q[n][i];
    p.finish();
    if (p.event(triso) > 0)
      left = m;
    else
      hi = m;
  }
  return (hi + left) * 0.5;
}
template <int D>
string flight(X x, X y, X end, int mode, int peak, int cap, double factor) {
  using R = V<D>;
  R u(x), w(y);
  if constexpr (D == 3) {
    u.x[1] = S;
    w.x[2] = S;
  }
  State<D> state = {R(-S), R(), R(S), R(), u, w, u, w};
  // Worker stacks can be smaller than a full variational workspace.
  auto storage = make_unique<Taylor<D>>();
  auto &step = *storage;
  Point p = point(state);
  X time = 0;
  int n = 0, peaks = 0;
  bool triso = mode == 1 || mode == 3 || mode == 4;
  ostringstream output;
  output.precision(17);
  double best = numeric_limits<double>::infinity(), when = 0, minsep = 1;
  auto emit = [&](X t, const State<D> &z) {
    output << " " << big(t);
    for (const auto &a : z)
      for (X c : a.x)
        output << " " << big(c);
  };
  auto candidate = [&](double t, double speed) {
    if (speed < best) {
      best = speed;
      when = t;
    }
  };
  while (time < end) {
    if (++n > cap)
      throw Stop{"step_limit"};
    X h = min(grid(p.step * factor), X(end - time));
    State<D> next = step.build(state, h);
    Point post = point(next);
    minsep = min(minsep, post.r);
    if (!(minsep > 1e-9))
      throw Stop{"small_distance"};
    // Mode 4 records both observables during ONE state integration.
    // The speed minimum is appended after the inertia events.
    auto detect = [&](bool inertia) {
      if (!inertia && time + h <= S)
        return false;
      double left = 0, e = p.event(inertia);
      if (!inertia && time < S) {
        left = real(S - time) / real(h);
        auto one = point(step.at(left));
        candidate(1., one.speed());
        e = one.event(false);
      }
      if (e > 0 && post.event(inertia) <= 0) {
        double t = locate(step, inertia, left);
        X at = time + times(h, grid(t));
        auto z = step.at(t);
        auto stop = point(z);
        if (inertia || mode != 4)
          ++peaks;
        if (inertia) {
          if (D == 1 && (mode == 1 || mode == 4)) {
            output << " " << real(at) << " " << stop.speed();
          } else if (peaks == peak) {
            emit(at, z);
            time = at;
            return true;
          }
        } else
          candidate(real(at), stop.speed());
      }
      return false;
    };
    if (mode != 2 && detect(triso))
      break;
    if (mode == 4)
      detect(false);
    time += h;
    p = post;
    state = next;
  }
  if (mode == 2)
    emit(time, state);
  if (mode == 0 || mode == 4) {
    candidate(real(time), p.speed());
    output << " " << when << " " << best;
  }
  ostringstream line;
  line.precision(17);
  line << n << " " << minsep << " " << peaks << output.str();
  return line.str();
}
} // namespace

extern "C" const char *integrate(const char *input) {
  static thread_local std::string out;
  try {
    std::istringstream request(input);
    Z x, y, t;
    int mode, der, peak, cap;
    double factor;
    if (!(request >> x >> y >> t >> mode >> der >> peak >> cap >> factor) ||
        t <= 0 || cap < 1 || mode < 0 || mode > 4 || (mode == 4 && der) ||
        factor <= 0 || factor >= 0.5)
      throw Stop{"arguments"};
    out =
        der ? flight<3>(small(x), small(y), small(t), mode, peak, cap, factor)
            : flight<1>(small(x), small(y), small(t), mode, peak, cap, factor);
  } catch (Stop e) {
    out = "!";
    out += e.reason;
  } catch (...) {
    out = "!exception";
  }
  return out.c_str();
}
