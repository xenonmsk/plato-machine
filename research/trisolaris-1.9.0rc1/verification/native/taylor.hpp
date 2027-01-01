#include <algorithm>
#include <array>
#include <cfenv>
#include <climits>
#include <limits>
#include <cmath>
#include <cstdint>
#include <gmpxx.h>
#include <iostream>
#include <stdexcept>
#include <vector>
using namespace std;
using Z = mpz_class;
void require(bool ok) {
  if (!ok)
    throw runtime_error("invalid bound");
}
// Closed intervals [x-r, x+r] on a fixed dyadic grid.
#if defined(__FAST_MATH__) || defined(FAST)
#error "Proof kernels require interval arithmetic and strict IEEE semantics"
#endif
static_assert(CHAR_BIT == 8 && sizeof(long) == 8 && GMP_NUMB_BITS == 64);
static_assert(sizeof(double) == 8 && std::numeric_limits<double>::is_iec559 &&
              std::numeric_limits<double>::digits == 53);
#include "wide.hpp"

#include "state.hpp"
template <int M> State<M> init(B *par, B energy, int side) {
  using T = D<M>;
  T a(par[0]), b(par[1]), u(par[2]), v(par[3]);
  if constexpr (M) {
    a.g[0] = b.g[1] = u.g[2] = v.g[3] = B(1);
  }
  auto w = -(a * 2 + b) * v / (a + b * 2),
       U = (b - a).inv() + (-a * 2 - b).inv() + (a + b * 2).inv();
  auto x =
      (((U + T(energy)) * 4 - u * u * 3 - (v * v + w * w + v * w) * 4).root() -
       u) /
      2;
  State<M> s = {a, T(), b, T(), u, v, x, w};
  if (side)
    s = {-b, T(), -a, T(), x, w, u, v};
  return s;
}
// Scaled Taylor coefficients in t/h. Last term is order N in both q and v.
template <int M> State<M> series(const State<M> &s, B h, int N, bool rem) {
  using T = D<M>;
  T H(h);
  static array<T, 4> q[130];
  require(N > 0 && N <= 120);
  static array<T, 2> d[3][128];
  static T a[3][128], b[3][128];
  T ai[3];

  for (int i = 0; i < 4; i++) {
    q[0][i] = s[i];
    q[1][i] = s[i + 4] * H;
  }
  State<M> y = s;
  for (int k = 0; k < N; k++) {
    T f[3][2];
    for (int l = 0; l < 3; l++) {
      auto &x = d[l];
      auto &r = a[l];
      auto &w = b[l];
      for (int i = 0; i < 2; i++)
        x[k][i] = diff(q[k].data(), l, i);
      T z;
      for (int j = 0; 2 * j < k; j++) {
        z.mac(x[j][0], x[k - j][0]);
        z.mac(x[j][1], x[k - j][1]);
      }
      z = z * 2;
      if (!(k % 2)) {
        z.mac(x[k / 2][0], x[k / 2][0]);
        z.mac(x[k / 2][1], x[k / 2][1]);
      }
      z.finish();
      r[k] = z;
      if (!k) {
        ai[l] = z.inv();
        w[0] = ai[l] * z.root().inv();
      } else {
        T u;
        for (int j = 1; j <= k; j++)
          u.mac(r[j] * (-2 * k - j), w[k - j]);
        u.finish();
        w[k] = u * ai[l] / (2 * k);
      }
      for (int j = 0; j <= k; j++)
        for (int i = 0; i < 2; i++)
          f[l][i].mac(w[j], x[k - j][i]);
      for (auto &v : f[l])
        v.finish();
    }
    for (int i = 0; i < 4; i++) {
      T force = i < 2 ? f[2][i] - f[1][i] : -f[2][i - 2] - f[0][i - 2];
      T v = force * H / (k + 1);
      q[k + 2][i] = v * H / (k + 2);
      if (!rem) {
        y[i] = y[i] + q[k + 1][i];
        y[i + 4] = y[i + 4] + v;
      } else if (k == N - 1) {
        y[i] = q[k + 1][i];
        y[i + 4] = v;
      }
    }
  }
  return y;
}

// Select a dyadic step from the nominal state. Inclusion is tested separately.
template <int M> B step_size(const State<M> &y, double factor, B left) {
  double dt = 10;
  for (int l = 0; l < 3; l++) {
    double d =
        hypot(diff(y.data(), l, 0).x.val(), diff(y.data(), l, 1).x.val());
    double vel =
        hypot(diff(y.data(), l, 4).x.val(), diff(y.data(), l, 5).x.val());
    dt = min(dt, min(sqrt(d * d * d / 2), d / vel));
  }
  double step48 = ldexp(dt * factor, 48);
  require(step48 >= 1 && step48 < 0x1p62);
  B h(W((long)step48) << (P - 48), 0);
  if (h.x >= left.x)
    h = left;

  require(h.x > h.r);
  return h;
}
