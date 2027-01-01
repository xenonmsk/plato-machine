// An independent fold check in Jacobi variables, with outward binary endpoints.
#include <algorithm>
#include <array>
#include <iostream>
#include <stdexcept>
#include <string>
using namespace std;
namespace {
using I = _BitInt(320);
using W = _BitInt(640);
constexpr int PREC = 288;
constexpr I S = I(1) << PREC;
constexpr I LIM = I(1) << 316;
void require(bool b, const char *msg) {
  if (!b)
    throw runtime_error(msg);
}
I read_i() {
  string s;
  cin >> s;
  require(s.size() > 0 && s.size() <= 80, "integer width");
  bool neg = s[0] == '-';
  require(s.size() - neg <= 79 && s.size() > neg, "bad integer");
  I n = 0;
  for (size_t j = neg; j < s.size(); j++) {
    auto a = string("0123456789abcdef").find(s[j]);
    require(a < 16, "hexadecimal digits");
    n = (n << 4) + a;
  }
  return neg ? -n : n;
}
string show(I k) {
  bool neg = k < 0;
  if (neg)
    k = -k;
  string r;
  do {
    r += "0123456789abcdef"[int(k & 15)];
    k >>= 4;
  } while (k);
  if (neg)
    r += '-';
  reverse(r.begin(), r.end());
  return r;
}
static_assert((W(-3) >> 1) == -2, "requires arithmetic shift");
I down(W a) {
  W t = a >> PREC;
  require(t > -LIM && t < LIM, "product overflow");
  return I(t);
}
I root(I a, bool inverse) {
  require(a > 0, "positive radii");
  I lo = 0, hi = LIM;
  W target = inverse ? W(S) * S : W(a) * S;
  require(W(hi) * (inverse ? a : hi) > target, "inverse overflow");
  while (hi - lo > 1) {
    I t = (lo + hi) >> 1;
    if (W(t) * (inverse ? a : t) <= target)
      lo = t;
    else
      hi = t;
  }
  return lo;
}
struct B {
  I l = 0, h = 0;
  B() = default;
  B(int n) : l(S * n), h(l) { require(n >= -256 && n <= 256, "small integer"); }
  B(I a, I b) : l(a), h(b) { require(a <= b && a > -LIM && b < LIM, "range"); }
  B operator+(const B &b) const { return B(l + b.l, h + b.h); }
  B operator-(const B &b) const { return B(l - b.h, h - b.l); }
  B operator-() const { return B(-h, -l); }
  B operator*(const B &b) const {
    if (l >= 0) {
      if (b.l >= 0)
        return B(down(W(l) * b.l), -down(-W(h) * b.h));
      if (b.h <= 0)
        return B(down(W(h) * b.l), -down(-W(l) * b.h));
      return B(down(W(h) * b.l), -down(-W(h) * b.h));
    }
    if (h <= 0)
      return -((-*this) * b);
    if (b.l >= 0)
      return B(down(W(l) * b.h), -down(-W(h) * b.h));
    if (b.h <= 0)
      return B(down(W(h) * b.l), -down(-W(l) * b.l));
    return B(down(min(W(l) * b.h, W(h) * b.l)),
             -down(-max(W(l) * b.l, W(h) * b.h)));
  }
  B operator/(int n) const {
    require(n > 0 && n <= 1000, "divisor");
    auto f = [&](I v) { return v >= 0 ? v / n : -((-v + n - 1) / n); };
    return B(f(l), -f(-h));
  }
  B sqrt() const { return B(root(l, false), root(h, false) + 1); }
  B inv() const { return B(root(h, true), root(l, true) + 1); }
  I lower() const { return max(I(0), max(l, -h)); }
  int sign() const { return (l > 0) - (h < 0); }
};
B read_b() {
  I a = read_i(), b = read_i();
  return B(a, b);
}
void put(string name, B a) {
  cout << name << " " << show(a.l) << " " << show(a.h) << "\n";
}
// Raw derivatives. For physical time h use endpoint differentiation.
template <int D> struct J {
  constexpr static int count = D == 3 ? 10 : D + 1;
  array<B, count> z;
  J() = default;
  J(B b, int k = 0) {
    z[0] = b;
    if (k > 0 && k <= D)
      z[k] = B(1);
  }
  J(int x) : J(B(x)) {}
  static int idx(int i, int j) { return 3 + i + (j - 1) * j / 2; }
  friend J operator+(const J &a, const J &b) {
    J r;
    for (int i = 0; i < count; i++)
      r.z[i] = a.z[i] + b.z[i];
    return r;
  }
  friend J operator-(const J &a, const J &b) {
    J r;
    for (int i = 0; i < count; i++)
      r.z[i] = a.z[i] - b.z[i];
    return r;
  }
  friend J operator*(const J &a, const J &b) {
    J r(a.z[0] * b.z[0]);
    for (int i = 1; i < count; i++)
      r.z[i] = a.z[0] * b.z[i] + a.z[i] * b.z[0];
    if constexpr (D == 3)
      for (int j = 1; j <= 3; j++)
        for (int i = 1; i <= j; i++) {
          auto &v = r.z[idx(i, j)];
          v = v + a.z[i] * b.z[j] + a.z[j] * b.z[i];
        }
    return r;
  }
  J operator/(int k) const {
    J r;
    for (int i = 0; i < count; i++)
      r.z[i] = z[i] / k;
    return r;
  }
  J scale(B b) const {
    J r;
    for (int i = 0; i < count; i++)
      r.z[i] = z[i] * b;
    return r;
  }
  J compose(B f, B g, B h) const {
    J r(f);
    for (int i = 1; i < count; i++)
      r.z[i] = z[i] * g;
    if constexpr (D == 3)
      for (int j = 1; j <= 3; j++)
        for (int i = 1; i <= j; i++) {
          int k = idx(i, j);
          r.z[k] = r.z[k] + z[i] * z[j] * h;
        }
    return r;
  }
  J sqrt() const {
    B s = z[0].sqrt(), g = s.inv() / 2;
    return compose(s, g, -(g * g * g + g * g * g));
  }
  J inv() const {
    B r = z[0].inv();
    return compose(r, -(r * r), r * r * r + r * r * r);
  }
};
template <int D, int N> struct Solver {
  using T = J<D>;
  using State = array<T, 8>;
  using Series = array<T, N + 1>;
  struct Force {
    Series x, y, d, r, c, w;
    T inv0;
    T conv(const Series &a, const Series &b, int k, int start = 0,
           int omit = 0) {
      T q;
      for (int i = start; i <= k - omit; i++)
        q = q + a[i] * b[k - i];
      return q;
    }
    array<T, 2> get(T a, T b, int k) {
      x[k] = a;
      y[k] = b;
      d[k] = conv(x, x, k) + conv(y, y, k);
      if (!k) {
        r[0] = d[0].sqrt();
        inv0 = r[0].inv() / 2;
      } else
        r[k] = (d[k] - conv(r, r, k, 1, 1)) * inv0;
      c[k] = conv(d, r, k);
      w[k] = k ? (T(0) - conv(c, w, k, 1)) * w[0] : c[0].inv();
      return {conv(x, w, k), conv(y, w, k)};
    }
  };
  T mass;
  array<State, N + 1> u;
  Force central, plus, minus;
  void expand(const State &first, B step, int order) {
    u[0] = first;
    for (int k = 0; k < order; k++) {
      const auto &p = u[k];
      auto &n = u[k + 1];
      auto f = central.get(p[0], p[1], k);
      auto a = plus.get(p[2] + p[0], p[3] + p[1], k);
      auto b = minus.get(p[2] - p[0], p[3] - p[1], k);
      for (int i = 0; i < 4; i++)
        n[i] = p[i + 4].scale(step) / (k + 1);
      for (int i = 0; i < 2; i++) {
        n[i + 4] = (f[i] / 4 + mass * (a[i] - b[i]) / 2).scale(-step) / (k + 1);
        n[i + 6] = ((mass + T(2)) * (a[i] + b[i]) / 2).scale(-step) / (k + 1);
      }
    }
  }
  State tube(const State &s, B step) {
    State z = s;
    B span = B(0, step.h);
    for (int t = 0; t < 24; t++) {
      expand(z, span, 1);
      bool ok = true;
      for (int i = 0; i < 8; i++)
        for (int j = 0; j < T::count; j++) {
          auto &v = z[i].z[j];
          auto g = s[i].z[j] + u[1][i].z[j];
          if (v.l < g.l && v.h > g.h)
            continue;
          auto pad = ((g.h - g.l) >> 2) + 128;
          v = B(g.l - pad, g.h + pad);
          ok = false;
        }
      if (ok)
        return z;
    }
    throw runtime_error("tube");
  }
  I speed = S, clearance = S, transverse = S, projection = S;
  string word;
  int orientation = 0, direction = 0, previous = 0;
  void geometry(const State &tube) {
    B z[8];
    for (int j = 0; j < 8; j++)
      z[j] = tube[j].z[0];
    B A = z[0] * z[0] + z[1] * z[1];
    clearance = min(clearance, (A + A + A + A).l);
    for (int k : {1, -1}) {
      B x = z[2] + B(k) * z[0], y = z[3] + B(k) * z[1];
      clearance = min(clearance, (x * x + y * y).l);
    }
    I v = 0;
    for (int i = 4; i < 8; i++)
      v = max(v, z[i].lower());
    speed = min(speed, v);
    require(speed > 0 && clearance > 0, "collision or rest");
    B cross = z[0] * z[3] - z[1] * z[2];
    if (cross.sign()) {
      require(!word.empty(), "initial endpoint");
      if (direction)
        require(cross.sign() == direction, "exit sign");
      else
        require(cross.sign() == orientation, "missed crossing");
      orientation = cross.sign();
      direction = 0;
      return;
    }
    B d = z[4] * z[3] - z[5] * z[2] + z[0] * z[7] - z[1] * z[6];
    transverse = min(transverse, d.lower());
    B dot = z[0] * z[2] + z[1] * z[3];
    B lo = A + dot, hi = A - dot;
    projection = min(projection, min(lo.lower(), hi.lower()));
    require(projection > 0 && transverse > 0, "degenerate syzygy");
    int middle = hi.h < 0 ? 1 : lo.h < 0 ? 2 : 3;
    if (direction)
      require(d.sign() == direction && middle == previous, "crossing switch");
    else {
      require(!orientation || d.sign() == -orientation, "entrance sign");
      direction = d.sign();
      previous = middle;
      word += char('0' + middle);
    }
  }
  T cost(B step, int count, bool tail) {
    T total, md = (mass + T(2)).inv();
    md = (md * md).scale(2);
    for (int k = tail ? count - 1 : 0; k < count; k++) {
      T v, ext;
      for (int j = 0; j <= k; j++) {
        v = v + u[j][6] * u[k - j][6] + u[j][7] * u[k - j][7];
        ext = ext + plus.d[j] * plus.w[k - j] + minus.d[j] * minus.w[k - j];
      }
      total = total + (v * md + ext).scale(step) / (k + 1);
    }
    return total;
  }
  // Re-centre wide graph states with the mean value theorem. This does not
  // propagate derivatives in h as a fourth independent jet variable.
  void centre_step(State &x, B step) {
    auto b = tube(x, step);
    expand(b, step, N);
    auto tail = u[N];
    expand(x, step, N - 1);
    x = tail;
    for (int j = N - 1; j >= 0; j--)
      for (int i = 0; i < 8; i++)
        x[i] = x[i] + u[j][i];
  }
  void tighten(State &x, const State &centre, const array<B, 4> &offset, int k,
               int n) {
    expand(x, B(1), 1);
    const B time = offset[3] * B(k) / n;
    State result = x;
    for (int i = 0; i < 8; i++)
      for (int j = 0; j <= 3; j++) {
        B range = centre[i].z[j] + time * u[1][i].z[j];
        for (int c = 1; c <= 3; c++) {
          int p = (j == 0) ? c : T::idx(min(c, j), max(c, j));
          range = range + x[i].z[p] * offset[c - 1];
        }
        const auto &q = x[i].z[j];
        result[i].z[j] = B(max(q.l, range.l), min(q.h, range.h));
      }
    x = result;
  }
  void run(array<B, 4> inp, int n) {
    auto [x, y, m, h] = inp;
    require(x.l > 0 && y.l > 0 && m.l > 0 && h.l > 0, "launch");
    mass = T(m, D == 3 ? 3 : 0);
    B step = h / n;
    State next{1, 0, 0, 0, 0, 0, T(x, 1).scale(3), T(y, 2).scale(3)};
    if constexpr (D == 8) {
      for (int i = 0; i < 8; i++)
        next[i] = T(next[i].z[0], i + 1);
    }
    T value;
    Solver<D, N> companion;
    array<B, 4> centre, offset;
    State base;
    bool wide = D == 3 && n == 126;
    if (wide) {
      for (int i = 0; i < 4; i++) {
        I mid = (inp[i].h + inp[i].l) / 2;
        centre[i] = B(mid, mid);
        offset[i] = inp[i] - centre[i];
      }
      companion.mass = T(centre[2], 3);
      base = State{
          1, 0, 0, 0, 0, 0, T(centre[0], 1).scale(3), T(centre[1], 2).scale(3)};
    }
    for (int k = 0; k < n; k++) {
      auto z = tube(next, step);
      geometry(z);
      expand(z, step, N);
      auto tail = u[N];
      if constexpr (D == 3)
        value = value + cost(step, N, true);
      expand(next, step, N - 1);
      if constexpr (D == 3)
        value = value + cost(step, N - 1, false);
      next = tail;
      for (int j = N - 1; j >= 0; j--)
        for (int i = 0; i < 8; i++)
          next[i] = next[i] + u[j][i];
      if constexpr (D == 3)
        if (wide) {
          companion.centre_step(base, centre[3] / n);
          tighten(next, base, offset, k + 1, n);
        }
    }
    require(word == "3123" && direction == -1 && next[1].z[0].lower() > 0,
            "orientation or word");
    expand(next, B(1), 2);
    cout << "jacobi 1 " << PREC << " " << N << " " << n << " " << D << " "
         << word << "\n";
    for (int i = 0; i < 4; i++)
      put("in" + to_string(i), inp[i]);
    for (int i = 0; i < 8; i++) {
      for (int j = 0; j < T::count; j++)
        put("z" + to_string(i) + to_string(j), next[i].z[j]);
      for (int j = 0; j <= D; j++)
        put("a" + to_string(i) + to_string(j), u[1][i].z[j]);
      if constexpr (D == 3)
        put("b" + to_string(i), u[2][i].z[0] * B(2));
    }
    if constexpr (D == 3) {
      for (int i = 0; i <= 3; i++)
        put("I" + to_string(i), value.z[i]);
      put("I4", cost(B(1), 1, false).z[0]);
    }
    put("speed", B(speed, speed));
    put("distance2", B(clearance, clearance));
    put("transverse", B(transverse, transverse));
    put("projection", B(projection, projection));
    cout << "pass\n";
  }
};
} // namespace
int main(int argc, char **argv) {
  try {
    require(argc == 3, "mode and steps");
    string mode = argv[1];
    int n = stoi(argv[2]);
    require(n >= 80 && n <= 512 && to_string(n) == argv[2], "steps");
    array<B, 4> in;
    for (auto &x : in)
      x = read_b();
    string extra;
    require(!(cin >> extra), "trailing data");
    if (mode == "center")
      Solver<0, 48>().run(in, n);
    else if (mode == "graph")
      Solver<3, 22>().run(in, n);
    else if (mode == "linear")
      Solver<8, 35>().run(in, n);
    else
      throw runtime_error("mode");
  } catch (exception &e) {
    cerr << e.what() << "\n";
    return 1;
  }
}
