// Reduced Cartesian equations, chart and first variations.
template <int M> struct D {
  B x;
  array<B, M> g;
  D(B a = B()) : x(move(a)) {}
  D operator+(const D &b) const {
    D c(x + b.x);
    for (int i = 0; i < M; i++)
      c.g[i] = g[i] + b.g[i];
    return c;
  }
  D operator-() const { return *this * (-1); }
  D operator-(const D &b) const { return *this + (-b); }
  D operator*(long n) const {
    D c(x * n);
    for (int i = 0; i < M; i++)
      c.g[i] = g[i] * n;
    return c;
  }
  D operator/(long n) const {
    D c(x / n);
    for (int i = 0; i < M; i++)
      c.g[i] = g[i] / n;
    return c;
  }
  void mac(const D &a, const D &b) {
    x.mac(a.x, b.x);
    for (int i = 0; i < M; i++) {
      g[i].mac(a.x, b.g[i]);
      g[i].mac(a.g[i], b.x);
    }
  }
  void finish() {
    x.finish();
    for (auto &b : g)
      b.finish();
  }
  D operator*(const D &b) const {
    D c;
    c.mac(*this, b);
    c.finish();
    return c;
  }
  D inv() const {
    D c(x.inv());
    for (int i = 0; i < M; i++)
      c.g[i] = -g[i] * c.x * c.x;
    return c;
  }
  D root() const {
    D c(x.root());
    for (int i = 0; i < M; i++)
      c.g[i] = g[i] / (c.x * 2);
    return c;
  }
  D operator/(const D &b) const { return *this * b.inv(); }
};
template <int M> using State = array<D<M>, 8>;
template <int M> D<M> diff(const D<M> *q, int l, int i) {
  return l == 2 ? q[i + 2] - q[i] : q[i + 2 * l] + q[i + 2 - 2 * l] * 2;
}
template <int M> State<M> rhs(const State<M> &s, X *d2 = nullptr) {
  D<M> f[3][2];
  State<M> y;
  for (int l = 0; l < 3; l++) {
    auto x = diff(s.data(), l, 0), z = diff(s.data(), l, 1);
    auto a = x * x + z * z;
    if (d2)
      *d2 = min(*d2, X(a.x.x - a.x.r));
    auto g = a.inv() * a.root().inv();
    f[l][0] = x * g;
    f[l][1] = z * g;
  }
  for (int i = 0; i < 4; i++)
    y[i] = s[i + 4];
  for (int i = 0; i < 2; i++) {
    y[i + 4] = f[2][i] - f[1][i];
    y[i + 6] = -f[2][i] - f[0][i];
  }
  return y;
}
template <int M> D<M> Iprime(const State<M> &s) {
  D<M> a;
  for (int i = 0; i < 4; i++)
    a = a + (s[i] * 2 + s[i ^ 2]) * s[i + 4];
  return a;
}
template <int M> array<D<M>, 5> chart(const State<M> &s) {
  auto x = s[2] - s[0], y = s[3] - s[1], u = s[6] - s[4], v = s[7] - s[5],
       r = (x * x + y * y).inv();
  auto a = (s[0] + s[2]) * (-3) / 2, b = (s[1] + s[3]) * (-3) / 2;
  auto p = (a * x + b * y) * r, q = (b * x - a * y) * r;
  a = (s[4] + s[6]) * (-3) / 2 - p * u + q * v;
  b = (s[5] + s[7]) * (-3) / 2 - p * v - q * u;
  return {p, q, (a * x + b * y) * r, (b * x - a * y) * r, Iprime(s)};
}
