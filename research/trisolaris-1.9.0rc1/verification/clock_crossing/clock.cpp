// Parameter variation of the two reflected half-turns at fixed rational
// rotation.
#include "../annulus_check/fixed.hpp"
namespace {
template <int m, int N> struct Worker {
  using T = V<m>;
  using State = array<T, 8>;
  using Series = array<T, N + 1>;
  using R = array<T, 4>;
  struct Pair {
    Series x, y, d, w;
    T inv;
    array<T, 2> next(T a, T b, int k) {
      x[k] = a;
      y[k] = b;
      T r;
      for (int j = 0; j <= k; ++j)
        r = r + x[j] * x[k - j] + y[j] * y[k - j];
      d[k] = r;
      if (k == 0) {
        inv = d[0].inv();
        w[0] = inv.root() * inv;
      } else {
        T q;
        for (int j = 1; j <= k; ++j)
          q = q + d[j] * w[k - j] * B(-2 * k - j);
        w[k] = q * inv / (2 * k);
      }
      T f, g;
      for (int j = 0; j <= k; ++j) {
        f = f + w[j] * x[k - j];
        g = g + w[j] * y[k - j];
      }
      return {f, g};
    }
  };
  Pair inner, minus, plus;
  array<State, N + 1> u;
  B a, b;
  T eps, c;
  void expand(const State &initial, B h, int degree) {
    u[0] = initial;
    const B iM = (a + b).inv();
    T ea = eps * (a * iM), eb = eps * (b * iM);
    T t1 = eps * eps * c * iM;
    T t2 = T(0) - eps * eps * eps * (T(a + b) + c) * sq(iM);
    for (int k = 0; k < degree; ++k) {
      const auto &x = u[k];
      auto &z = u[k + 1];
      auto f = inner.next(x[0], x[1], k);
      auto g = minus.next(x[2] - ea * x[0], x[3] - ea * x[1], k);
      auto l = plus.next(x[2] + eb * x[0], x[3] + eb * x[1], k);
      for (int j = 0; j < 4; ++j)
        z[j] = x[4 + j] * h / (k + 1);
      for (int j = 0; j < 2; ++j) {
        z[j + 4] = (t1 * (g[j] - l[j]) - f[j]) * h / (k + 1);
        z[j + 6] = t2 * (g[j] * b + l[j] * a) * h / (k + 1);
      }
    }
  }
  State tube(const State &start, B h) {
    State box = start;
    for (int j = 0; j < 30; ++j) {
      expand(box, 1, 1);
      bool ok = true;
      for (int k = 0; k < 8; ++k)
        for (int l = 0; l < m; ++l) {
          B &x = box[k].b[l];
          B y =
              start[k].b[l] + B(min(I(0), h.l), max(I(0), h.r)) * u[1][k].b[l];
          if (!y.inside(x)) {
            ok = false;
            I grow = (y.r - y.l) / 5 + 256;
            x = B(min(y.l, start[k].b[l].l) - grow,
                  max(y.r, start[k].b[l].r) + grow);
          }
        }
      if (ok)
        return box;
    }
    throw std::runtime_error("tube");
  }
  I margin = S;
  void geometry(const State &z, int sign, B h) {
    B x = z[0].val(), y = z[1].val(), r = z[2].val(), t = z[3].val();
    B X = sq(x) + sq(y), Y = sq(r) + sq(t);
    B spin = x * z[5].val() - y * z[4].val();
    B far = (r * z[7].val() - t * z[6].val()) * B(sign);
    for (auto v : {X, Y - sq(eps.val()) * X, spin, far, X * B(6) - spin * h,
                   Y * B(3) / 2 - far * h})
      margin = min(margin, v.l);
    check(margin > 0, "geometry");
  }
  R project(const State &z, B t) {
    return {z[1] - z[0] * t, z[4] + z[5] * t, z[3] - z[2] * t, z[6] + z[7] * t};
  }
  void run(array<B, 5> init, B tan, int sign, int count, bool proof,
           bool slab = false) {
    eps = T(init[2], 3);
    c = T(init[4], 4);
    I tc = (init[3].l + init[3].r) / 2;
    B h = (slab ? B(tc, tc) : init[3]) / count;
    State p{1, 0, 1, 0, 0, T(init[0], 1), 0, T(init[1], 2)};
    for (int i = 0; i < count; i++) {
      State t{};
      if (proof) {
        auto box = tube(p, h);
        geometry(box, sign, init[3]);
        expand(box, h, N);
        t = u[N];
      }
      expand(p, h, N - 1);
      p = t;
      for (int k = N - 1; k >= 0; --k)
        for (int j = 0; j < 8; ++j)
          p[j] = p[j] + u[k][j];
    }
    if (slab) {
      p = tube(p, init[3] - B(tc, tc));
      geometry(p, sign, init[3]);
    }
    B left = -p[0].val() - p[1].val() * tan,
      right = p[2].val() + p[3].val() * tan;
    margin = min(margin, min(left.l, right.l));
    check(margin > 0, "orientation");
    auto f = project(p, tan);
    if (slab)
      f[1] = p[0] * p[4] + p[1] * p[5];
    for (auto x : f)
      write(x.val());
    if constexpr (m == 5) {
      expand(p, 1, 1);
      auto tau = project(u[1], tan);
      if (slab)
        tau[1] = p[4] * p[4] + p[5] * p[5] + p[0] * u[1][4] + p[1] * u[1][5];
      for (int i = 0; i < 4; ++i) {
        for (int j = 1; j <= 3; ++j)
          write(f[i].b[j]);
        write(tau[i].val());
        write(f[i].b[4]);
      }
      write(B(margin, margin));
      // Partial derivative of the four residuals with respect to tan(phi).
      for (B x :
           {-p[0].val(), slab ? B(0) : p[5].val(), -p[2].val(), p[7].val()})
        write(x);
    }
  }
};
template <int m, int N>
void solve(const array<B, 5> &init, B tan, int sign, B a, B b, int count,
           bool proof, bool slab = false) {
  Worker<m, N> w;
  w.a = a;
  w.b = b;
  w.run(init, tan, sign, count, proof, slab);
}
} // namespace
int main() {
  try {
    int a, b, sign;
    std::string mode;
    std::cin >> mode >> a >> b >> sign;
    check(std::cin.good() && a >= 1 && a <= 10 && b >= 1 && b <= 10 &&
              (sign == 1 || sign == -1),
          "input");
    B tan = read();
    array<B, 5> z;
    for (auto &x : z)
      x = read();
    check(z[0].l > 0 && (z[1] * B(sign)).l > 0 && z[2].l > 0 &&
              z[2].r < S / 2 && z[3].l > 0 && z[4].l > 0,
          "sign");
    std::string extra;
    check(!(std::cin >> extra), "extra");
    if (mode == "rough")
      solve<5, 18>(z, tan, sign, a, b, 36, false);
    else if (mode == "refine")
      solve<1, 38>(z, tan, sign, a, b, 78, false);
    else if (mode == "slope")
      solve<5, 30>(z, tan, sign, a, b, 60, false);
    else if (mode == "point")
      solve<1, 44>(z, tan, sign, a, b, 112, true);
    else if (mode == "box")
      solve<5, 25>(z, tan, sign, a, b, 108, true);
    else if (mode == "wide")
      solve<5, 16>(z, tan, sign, a, b, 52, true, true);
    else if (mode == "anchor")
      solve<1, 22>(z, tan, sign, a, b, 56, true, true);
    else
      throw std::runtime_error("unknown profile");
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
}
