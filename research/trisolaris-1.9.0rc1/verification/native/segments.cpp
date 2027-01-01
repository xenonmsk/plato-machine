#include "taylor.hpp"
template <int M> State<M> tube(const State<M> &s, B h, X &dm) {
  B span(h.x / 2, h.x / 2 + h.r + 1);
  State<M> z = s;
  for (int it = 0; it < 15; it++) {
    auto f = rhs(z, &dm);
    bool ok = true;
    for (int i = 0; i < 8; i++) {
      auto c = s[i] + f[i] * D<M>(span);
      auto expand = [&](B &b, const B &a) {
        X width = ax(a.x - b.x) + a.r;
        if (width > b.r) {
          ok = false;
          b.r = checked((W(width) * 5 >> 2) + 10);
        }
      };
      expand(z[i].x, c.x);
      for (int j = 0; j < M; j++)
        expand(z[i].g[j], c.g[j]);
    }
    if (ok)
      return z;
  }
  throw runtime_error("tube");
}
#include "crossings.hpp"
using V8 = array<B, 8>;
using Mat = array<V8, 8>;
B zeroRadius(B v) {
  v.r = 0;
  return v;
}
B sizeBall(X a) {
  require(a >= 0);
  return B(W(a), W(0));
}
B absBall(B v) { return sizeBall(v.mag()); }
V8 timesVec(const Mat &m, const V8 &v) {
  V8 r{};
  for (int i = 0; i < 8; i++)
    for (int j = 0; j < 8; j++)
      r[i].mac(m[i][j], v[j]);
  return r;
}
// Centre plus a sum of generators times independent coefficients in [-1,1].
// Split the segment Jacobian into a midpoint map and an error matrix.
// Retain the transformed directions and append axis-aligned error bounds.
struct Affine {
  V8 c;
  vector<V8> g;
  V8 radii() const {
    V8 r{};
    for (auto &v : g)
      for (int i = 0; i < 8; i++)
        r[i] = r[i] + absBall(v[i]);
    return r;
  }
  void append(V8 e) {
    for (int i = 0; i < 8; i++) {
      auto width = checked(W(c[i].r) + e[i].mag());
      if (width) {
        V8 v{};
        v[i] = sizeBall(width);
        g.push_back(v);
      }
      c[i].r = 0;
    }
  }
  V8 hull() const {
    auto r = radii();
    V8 u = c;
    for (int i = 0; i < 8; i++)
      u[i].r = r[i].mag();
    return u;
  }
  void push(const Mat &J, const V8 *centre, const V8 &timeError = {}) {
    // For a trajectory, expansion at c has image centre. For a tangent, J acts
    // on c.
    Mat mid = J, err = J;
    for (int i = 0; i < 8; i++)
      for (int j = 0; j < 8; j++) {
        err[i][j] = sizeBall(J[i][j].r);
        mid[i][j].r = 0;
      }
    V8 r = radii();
    if (centre)
      c = *centre;
    else {
      for (int i = 0; i < 8; i++)
        r[i] = r[i] + absBall(c[i]);
      c = timesVec(mid, c);
    }
    V8 defects = timesVec(err, r);
    for (int i = 0; i < 8; i++)
      defects[i] = defects[i] + absBall(timeError[i]);
    for (auto &v : g)
      v = timesVec(mid, v);
    append(defects);
  }
};
template <int M> void advance_step(State<M> &s, const State<M> &z, B h, int n) {
  auto rem = series(z, h, n, true);
  s = series(s, h, n - 1, false);
  for (int i = 0; i < 8; i++) {
    s[i].x.r = checked(W(s[i].x.r) + rem[i].x.mag());
    for (int j = 0; j < M; j++)
      s[i].g[j].r = checked(W(s[i].g[j].r) + rem[i].g[j].mag());
  }
}
template <int M> void output(const State<M> &s, int steps, X dm) {
  auto out = chart(s);
  State<1> y;
  auto f = rhs(s);
  for (int i = 0; i < 8; i++) {
    y[i].x = s[i].x;
    y[i].g[0] = f[i].x;
  }
  auto time = chart(y);
  cout << steps << " " << big(dm) << " ";
  for (auto &j : s)
    cout << j.x;
  for (int i = 0; i < 5; i++) {
    cout << out[i].x;
    for (auto &g : out[i].g)
      cout << g;
    cout << time[i].g[0];
  }
  cout << endl;
}
void run() {
  require(fegetround() == FE_TONEAREST);
  int tile, nb, np, side, endpoint;
  double factor;
  Z rad, E;
  cin >> tile >> nb >> np >> factor >> rad >> E >> side >> endpoint;
  require(cin.good() && factor > 0 && factor < 1 &&
          (endpoint == 0 || endpoint == 1) && tile > 0 && nb > 1 && np > 1 &&
          nb <= 120 && np <= 120 && rad > 0 && E < 0 &&
          (side == 0 || side == 1));
  B par[6], point[6];
  Z z0;
  for (int i = 0; i < 6; i++) {
    cin >> z0;
    point[i].x = par[i].x = smallZ(z0);
    par[i].r = smallZ(rad);
  }
  require(cin.good() && par[4].x > par[4].r && par[5].x > par[5].r);
  B energy;
  energy.x = smallZ(E);
  auto s = init<4>(par, energy, side);
  auto p = init<0>(point, energy, side);
  Affine box, pt, col[4];
  for (int i = 0; i < 8; i++) {
    pt.c[i] = p[i].x;
    box.c[i] = p[i].x;
    box.c[i].r = max(pt.c[i].r, checked(W(ax(s[i].x.x - p[i].x.x)) + s[i].x.r));
    for (int j = 0; j < 4; j++)
      col[j].c[i] = s[i].g[j];
  }
  box.append({});
  pt.append({});
  for (auto &v : col)
    v.append({});
  B left = par[4 + side];
  X dm = 100 * S;
  int steps = 0;
  bool tail = false;
  string word = "0";
  int sign = 0;
  while (left.x > 0) {
    auto hull = box.hull();
    auto ph = pt.hull();
    State<8> y;
    V8 dtErr{};
    for (int i = 0; i < 8; i++) {
      require(hull[i].x == ph[i].x);
      hull[i].r = max(hull[i].r, ph[i].r);
      y[i].x = hull[i];
      y[i].g[i] = B(1);
      p[i].x = zeroRadius(hull[i]);
    }
    for (int u = 0; u < tile && left.x > 0; u++) {
      B h = step_size(y, factor, left);
      require(h.x > h.r && ++steps < 20000);
      auto z = tube(y, h, dm);
      bool moving = false;
      for (int j = 4; j < 8; j++)
        if (z[j].x.low() > 0)
          moving = true;
      if (!moving || tail) {
        tail = true;
        auto f = rhs(z);
        D<8> slope;
        for (int j = 0; j < 4; j++)
          slope = slope + (z[j] * 2 + z[j ^ 2]) * f[j + 4] +
                  (z[j + 4] * 2 + z[(j ^ 2) + 4]) * z[j + 4];
#ifndef EXTENDED
        require(endpoint);
#endif
        // At a root every joint has zero dilatation. Strict decrease
        // excludes all earlier stops on this terminal interval. A joint
        // still has to exclude zero velocity at the final instant itself.
        require(slope.x.x + slope.x.r < 0);
      }
      if (h.r) {
        auto f = rhs(z);
        for (int i = 0; i < 8; i++)
          dtErr[i] = absBall(f[i].x) * sizeBall(h.r);
      }
      advance_step(y, z, h, nb);
      B hp = zeroRadius(h);
      auto zp = tube(p, hp, dm);
      advance_step(p, zp, hp, np);
      int next = orientation(area2(y));
      if (!next)
        throw runtime_error("endpoint area");
      if (!orientation(area2(z))) {
        if (!orientation(area_speed(z)))
          throw runtime_error("area speed");
        if (sign && next != sign)
          word += char('0' + middle(z));
      } else
        require(sign == next);
      sign = next;
      left.x -= h.x;
    }
    Mat J;
    V8 image;
    for (int i = 0; i < 8; i++) {
      J[i] = y[i].g;
      image[i] = p[i].x;
    }
    box.push(J, &image, dtErr);
    pt.push(J, &image);
    for (auto &v : col)
      v.push(J, nullptr);
  }
  auto h = box.hull(), a = pt.hull();
  for (int i = 0; i < 8; i++) {
    s[i].x = h[i];
    p[i].x = a[i];
  }
  for (int j = 0; j < 4; j++) {
    auto t = col[j].hull();
    for (int i = 0; i < 8; i++)
      s[i].g[j] = t[i];
  }
  if (!endpoint) {
    bool moving = false;
    for (int j = 4; j < 8; ++j)
      if (s[j].x.low() > 0)
        moving = true;
    if (!moving)
      throw runtime_error("unresolved interior joint");
  }
  output(s, steps, dm);
  output(p, steps, dm);
  cout << word << endl;
}
int main() {
  try {
    run();
  } catch (const exception &e) {
    cerr << e.what() << endl;
    return 2;
  }
}
