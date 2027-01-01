// l1 majorants on the closed unit disk. a is the scalar absolute sum,
// b the maximum over variational columns of their respective absolute sums.
struct Upper {
  double a = 0, b = 0;
  Upper operator+(Upper v) const { return {a + v.a, b + v.b}; }
  Upper operator*(Upper v) const { return {a * v.a, a * v.b + b * v.a}; }
  Upper operator*(double d) const { return {a * d, b * d}; }
  Upper join(Upper v) const {
    require(isfinite(v.a) && isfinite(v.b) && isfinite(a) && isfinite(b));
    return {max(a, v.a), max(b, v.b)};
  }
  Upper widen() const { return {a * 1.000000001 + 1.e-150, b * 1.000000001 + 1.e-150}; }
  bool covers(Upper v) const { return a >= v.a && b >= v.b && isfinite(a) && isfinite(b); }
};
template <int M> Upper norm(const D<M> &x) {
  Upper h{x.x.m + x.x.r, 0};
  for (auto c : x.g)
    h.b = max(h.b, c.m + c.r);
  return h.widen();
}
struct Major {
  Upper total, nonconstant;
  Upper a[128], sums[129];
  template <class Fn> void fill(int n, Fn get) {
    sums[n] = {};
    for (int k = n - 1; k >= 0; k--) {
      a[k] = norm(get(k));
      sums[k] = sums[k + 1] + a[k];
    }
    total = sums[0].widen();
    nonconstant = sums[1].widen();
  }
  Upper high(int n, const Major &v) const {
    Upper s{};
    for (int k = 1; k < n; k++)
      s = s + a[k] * v.sums[n - k];
    return s.widen();
  }
};
template <int M> void inflate(D<M> &v, Upper u) {
  v.x.r = (v.x.r + u.a) * grow;
  for (auto &g : v.g)
    g.r = (g.r + u.b) * grow;
}
template <int M>
void tail(State<M> &y, Ball h, int n, const array<D<M>, 4> q[], const array<D<M>, 2> d[3][128],
          const D<M> a[3][128], const D<M> b[3][128], const D<M> ai[3]) {
  struct Eq {
    Upper xsum[2], base[2], aa, ap, bs, ab, bx[2], inv;
  };
  Eq eq[3]{};
  const double dt = (h.m + h.r) * grow;
  for (int l = 0; l < 3; l++) {
    Major A{}, B{}, X{};
    A.fill(n, [&](int k) { return a[l][k]; });
    B.fill(n, [&](int k) { return b[l][k]; });
    Eq &e = eq[l];
    e.ap = A.nonconstant;
    e.bs = B.total;
    e.ab = A.high(n, B);
    e.inv = norm(ai[l]);
    for (int i = 0; i < 2; i++) {
      X.fill(n, [&](int k) { return d[l][k][i]; });
      e.xsum[i] = X.total;
      e.aa = e.aa + X.high(n, X);
      e.base[i] = (norm(diff(q[n].data(), l, i)) + norm(diff(q[n + 1].data(), l, i))).widen();
      e.bx[i] = B.high(n, X);
    }
  }
  Upper Q{}, BT[3]{}, V{};
  bool ok = false;
  for (int it = 0; it < 18; it++) {
    Upper f[3]{}, u[3]{};
    for (int l = 0; l < 3; l++) {
      auto &e = eq[l];
      Upper at = e.aa;
      for (int i = 0; i < 2; i++) {
        auto xt = e.base[i] + Q * 3;
        at = at + xt * (e.xsum[i] * 2 + xt);
        f[l] = f[l].join((e.bx[i] + xt * e.bs + BT[l] * (e.xsum[i] + xt)).widen());
      }
      u[l] = (e.inv * (e.ab + e.ap * BT[l] + at * (e.bs + BT[l])) * 1.5).widen();
    }
    V = ((f[2] + f[0].join(f[1])) * (dt / (n + 1))).widen();
    Upper qnext = (V * (dt / (n + 2))).widen();
    if (Q.covers(qnext) && BT[0].covers(u[0]) && BT[1].covers(u[1]) && BT[2].covers(u[2])) {
      ok = true;
      break;
    }
    Q = Q.join(qnext * 1.5);
    for (int j = 0; j < 3; j++)
      BT[j] = BT[j].join(u[j] * 1.5);
  }
  if (!ok)
    throw runtime_error("no tail inclusion");
  for (int i = 0; i < 4; i++) {
    width[i] += Q.a + norm(q[n + 1][i]).a;
    width[i + 4] += V.a;
    y[i] = y[i] + q[n + 1][i];
    inflate(y[i], Q);
    inflate(y[i + 4], V);
  }
}
