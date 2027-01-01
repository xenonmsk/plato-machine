namespace calc {
using I = __int128;
constexpr long base = 1L << 56, mask = base - 1;
constexpr double guard = 1. + 0x1p-40, grow = guard;
const double tiny = ldexp(1., -P);
constexpr int L = DIGITS;
static_assert(L >= 4 && L <= 9 && P == 56 * (L - 1));
struct Ball {
  long w[L + 1] = {};
  int first = L;
  double r = 0, m = 0;
  void mag() {
    int j = 0;
    while (j < L && w[j] == 0)
      ++j;
    first = j;
    if (j == L) {
      m = 0;
      return;
    }
    double u = abs(double(w[j]));
    if (j + 1 < L)
      u += 0x1p-56 * (abs(double(w[j + 1])) + 1.);
    m = ldexp(u * guard, -56 * j);
  }
  void bound() {
    require(w[0] > -(1L << 48) && w[0] < (1L << 48));
    mag();
  }
  static Ball from(const B &b) {
    Ball a;
    Z n = b.x;
    for (int i = L - 1; i >= 1; i--) {
      long v = mpz_get_ui(n.get_mpz_t()) & mask;
      if (n < 0)
        v = (-v) & mask;
      if (v >= base / 2)
        v -= base;
      a.w[i] = v;
      n -= v;
      n >>= 56;
    }
    require(mpz_fits_slong_p(n.get_mpz_t()));
    a.w[0] = n.get_si();
    a.bound();
    a.r = b.r.get_d() * tiny * guard;
    return a;
  }
  B to() const {
    Z a = w[0];
    for (int i = 1; i < L; i++) {
      a <<= 56;
      a += w[i];
    }
    require(isfinite(r) && r >= 0 && r < 1.e30);
    return B(a, Z(ldexp(r, P)) + 1);
  }
  template <int sign> Ball sum(const Ball &b) const {
    Ball a;
    long carry = 0;
    for (int k = L - 1; k >= 1; k--) {
      long x = w[k] + sign * b.w[k] + carry;
      carry = (x + base / 2) >> 56;
      a.w[k] = ((x + base / 2) & mask) - base / 2;
    }
    a.w[0] = w[0] + sign * b.w[0] + carry;
    a.r = (r + b.r) * guard;
    a.bound();
    return a;
  }
  Ball operator+(const Ball &b) const { return sum<1>(b); }
  Ball operator-(const Ball &b) const { return sum<-1>(b); }
  Ball operator-() const {
    Ball c = *this;
    for (auto &x : c.w)
      x = -x;
    return c;
  }
  Ball operator*(long n) const {
    require(abs(n) <= 360);
    Ball a;
    I carry = 0;
    for (int k = L - 1; k >= 1; k--) {
      I x = I(w[k]) * n + carry;
      carry = (x + base / 2) >> 56;
      a.w[k] = (long(x + base / 2) & mask) - base / 2;
    }
    a.w[0] = w[0] * n + long(carry);
    a.r = r * abs(n) * guard;
    a.bound();
    return a;
  }
  Ball inv() const { return from(to().inv()); }
  Ball root() const { return from(to().root()); }
  Ball operator*(const Ball &b) const;
  Ball operator/(long n) const {
    require(n > 0 && n <= 256);
    static Ball v[257];
    if (!v[n].m)
      v[n] = from(B(S / n, 1));
    return *this * v[n];
  }
};
struct Acc {
  I limb[L + 1] = {};
  double r = 0;
  template <int j0>
  inline __attribute__((always_inline)) void dot(const long *x, const long *y) {
#pragma clang loop unroll(full)
    for (int i = 0; i <= L - j0; i++) {
#pragma clang loop unroll(full)
      for (int j = 0; j <= L - j0; j++)
        if (i + j <= L - j0)
          limb[i + j + j0] += I(x[i]) * y[j];
    }
  }
  inline __attribute__((always_inline)) void mac(const Ball &x, const Ball &y) {
    const long *a = x.w + x.first, *b = y.w + y.first;
    switch (x.first + y.first) {
    case 0:
      if constexpr (L >= 0)
        dot<0>(a, b);
      break;
    case 1:
      if constexpr (L >= 1)
        dot<1>(a, b);
      break;
    case 2:
      if constexpr (L >= 2)
        dot<2>(a, b);
      break;
    case 3:
      if constexpr (L >= 3)
        dot<3>(a, b);
      break;
    case 4:
      if constexpr (L >= 4)
        dot<4>(a, b);
      break;
    case 5:
      if constexpr (L >= 5)
        dot<5>(a, b);
      break;
    case 6:
      if constexpr (L >= 6)
        dot<6>(a, b);
      break;
    case 7:
      if constexpr (L >= 7)
        dot<7>(a, b);
      break;
    case 8:
      if constexpr (L >= 8)
        dot<8>(a, b);
      break;
    case 9:
      if constexpr (L >= 9)
        dot<9>(a, b);
      break;
    }
    r += x.m * y.r + (y.m + y.r) * x.r + (L * L + 2) * tiny;
  }
  Ball finish() {
    Ball c;
    I carry = limb[L] >> 56;
    for (int i = L - 1; i >= 1; i--) {
      I x = limb[i] + carry;
      c.w[i] = (long(x + base / 2) & mask) - base / 2;
      carry = (x + base / 2) >> 56;
    }
    I a = limb[0] + carry;
    require(a < (I(1) << 48) && a > -(I(1) << 48));
    c.w[0] = long(a);
    c.r = r * guard;
    c.mag();
    return c;
  }
};
Ball Ball::operator*(const Ball &b) const {
  Acc a;
  a.mac(*this, b);
  return a.finish();
}
using State = array<Ball, 8>;
Ball diff(const Ball *q, int l, int i) {
  return l == 2 ? q[i + 2] - q[i] : q[i + 2 * l] + q[i + 2 - 2 * l] * 2;
}
double width[8];
#include "point_tail.hpp"
State series(const State &s, Ball h, int N) {
  static array<Ball, 4> q[130];
  static array<Ball, 2> d[3][128];
  static Ball a[3][128], b[3][128];
  Ball ai[3];
  require(N >= 2 && N <= 120);
  for (int i = 0; i < 4; i++) {
    q[0][i] = s[i];
    q[1][i] = s[i + 4] * h;
  }
  State y = s;
  for (auto &u : width)
    u = 0;
  for (int k = 0; k < N; k++) {
    Ball f[3][2];
    for (int l = 0; l < 3; l++) {
      auto &x = d[l];
      auto &r = a[l];
      auto &w = b[l];
      for (int i = 0; i < 2; i++)
        x[k][i] = diff(q[k].data(), l, i);
      Acc z;
      for (int j = 0; 2 * j < k; j++) {
        z.mac(x[j][0], x[k - j][0]);
        z.mac(x[j][1], x[k - j][1]);
      }
      Ball zk = z.finish() * 2;
      if (!(k % 2))
        for (int i = 0; i < 2; i++)
          zk = zk + x[k / 2][i] * x[k / 2][i];
      r[k] = zk;
      if (k == 0) {
        ai[l] = zk.inv();
        w[0] = ai[l] * zk.root().inv();
      } else {
        Acc u;
        for (int j = 1; j <= k; j++)
          u.mac(r[j] * (-2 * k - j), w[k - j]);
        w[k] = u.finish() * ai[l] / (2 * k);
      }
      for (int i = 0; i < 2; i++) {
        Acc sum;
        for (int j = 0; j <= k; j++)
          sum.mac(w[j], x[k - j][i]);
        f[l][i] = sum.finish();
      }
    }
    for (int i = 0; i < 4; i++) {
      Ball force = i < 2 ? f[2][i] - f[1][i] : -f[2][i - 2] - f[0][i - 2];
      Ball v = force * h / (k + 1);
      q[k + 2][i] = v * h / (k + 2);
      y[i] = y[i] + q[k + 1][i];
      y[i + 4] = y[i + 4] + v;
    }
  }
  tail(y, h, N, q, d, a, b, ai);
  return y;
}
} // namespace calc
