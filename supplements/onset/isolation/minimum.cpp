// Relative Cartesian equations and enclosure kernel shared with the two
// witnesses.
#define main archived_main
#include "arc.cpp"
#undef main
namespace {
using Row4 = array<B, 4>;
struct D4 {
  B val;
  Row4 diff{};
  D4(int i) : val(i) {}
  D4(B x, int k = -1) : val(x) {
    if (k >= 0)
      diff[k] = 1;
  }
};
D4 operator+(D4 a, const D4 &b) {
  a.val = a.val + b.val;
  for (int k = 0; k < 4; k++)
    a.diff[k] = a.diff[k] + b.diff[k];
  return a;
}
D4 operator-(D4 a, const D4 &b) {
  a.val = a.val - b.val;
  for (int k = 0; k < 4; k++)
    a.diff[k] = a.diff[k] - b.diff[k];
  return a;
}
D4 operator*(D4 a, const D4 &b) {
  for (int k = 0; k < 4; k++)
    a.diff[k] = a.val * b.diff[k] + a.diff[k] * b.val;
  a.val = a.val * b.val;
  return a;
}
D4 operator/(D4 a, const D4 &b) {
  a.val = a.val / b.val;
  for (int k = 0; k < 4; k++)
    a.diff[k] = (a.diff[k] - a.val * b.diff[k]) / b.val;
  return a;
}
D4 radical(D4 a) {
  a.val = sqrt(a.val);
  for (auto &v : a.diff)
    v = v / (2 * a.val);
  return a;
}
using Start = array<D4, 8>;
const char *l0 = "0.279684204267553050682304";
const char *u0 = "1.401141134360257543433852";
Start section(B radius, bool small = false) {
  D4 l(B::parse(l0).extra(radius), 0), u(B::parse(u0).extra(radius), 1);
  D4 a(B(0).extra(small ? B(0) : radius), 2),
      b(B(0).extra(small ? B(0) : radius), 3);
  D4 d = (1 + 1 / (l * (1 - l))) / u;
  D4 R = d * radical((1 + l * l + (1 - l) * (1 - l)) / 3);
  D4 w = radical(2 * (u - 1) - a * a - b * b), scale = radical(3) * R;
  D4 q = 0 - d, h = (l - 1) * d;
  return {q,
          0,
          h,
          0,
          a * q / R + b * (1 - 2 * l) * d / scale,
          w * (1 - 2 * l) * d / scale,
          a * h / R - b * (1 + l) * d / scale,
          0 - w * (1 + l) * d / scale};
}
Trajectory start(const Start &x) {
  State p, r;
  for (int j = 0; j < 8; j++) {
    p[j] = x[j].val.mid();
    r[j] = x[j].val.rad();
  }
  return Trajectory(p, r);
}
const char *peak = "4.53923776354632";
const char *half_cycle = "9.993616085505193";
const int weights[8][8] = {
#include "weights.inc"
};
B uncertainty() { return B::pow2(-33); }
void find_peak(const State &a, const State &z, const B &t, const B &h,
               int depth = 0) {
  B U = sum_inverse(z);
  if (B(4) / 3 < U) {
    if (U < B::parse("4.001"))
      return;
    if (t + h < B::parse("4.99")) {
      if (sign(derivatives(z).first))
        return;
      if ((t - B::parse(peak)).upperabs() + h < uncertainty())
        return;
    }
  }
  test(depth < 55, "peak localization");
  const auto half = h / 2;
  State m, tail, z0, z1;
  Series series;
  series.evaluate(a, half, &m, nullptr, false);
  series.evaluate(z, half, &tail, nullptr, true);
  for (int j = 0; j < 8; j++)
    m[j] = m[j].extra(tail[j].upperabs());
  tube(z0, a, (half / 2).extra(half / 2));
  tube(z1, m, (half / 2).extra(half / 2));
  find_peak(a, z0, t, half, depth + 1);
  find_peak(m, z1, t + half, half, depth + 1);
}

void advance_to(Trajectory &tr, B &t, B target, bool locate = false) {
  for (;;) {
    test(tr.chain.steps < 5000, "limit");
    B left = target - t;
    double proposed = tr.scale();
    test(proposed > 1.e-10 && isfinite(proposed), "step");
    bool last = left.approx() < proposed * 1.07;
    B h = last ? left : B::dbl(proposed);
    test(h.positive(), "time step");
    if (locate) {
      State a = tr.range(), z;
      tube(z, a, (h / 2).extra(h / 2));
      find_peak(a, z, t, h);
    }
    tr.step(h);
    t = t + h;
    if (last)
      return;
  }
}
Row4 sensitivity(const Trajectory &tr, const Start &st) {
  State at = tr.range(), box;
  B rad = 2 * uncertainty();
  Geometry geom = tube(box, at, B(0).extra(rad));
  B z = rad * maximum(B(1), norm(geom.g));
  test(z < B(1) / 2 && sum_inverse(box) < B(4002) / 1000, "potential or variation");
  Row4 row{};
  for (int k = 0; k < 4; k++) {
    State column{};
    B size;
    for (int i = 0; i < 8; i++) {
      for (int j = 0; j < 8; j++)
        column[i] = column[i] + tr.accumulated.get(i, j) * st[j].diff[k];
      size = maximum(size, column[i].upperabs());
    }
    for (B &x : column)
      x = x.extra(2 * z * size);
    for (int pair = 0; pair < 3; pair++) {
      auto x = frame(box, pair, 0), y = frame(box, pair, 1);
      auto d = sq(x) + sq(y);
      row[k] =
          row[k] - (x * frame(column, pair, 0) + y * frame(column, pair, 1)) /
                       (d * sqrt(d));
    }
  }
  return row;
}
void prove(int n) {
  B radius = B::pow2(-n), p = B::parse(peak), H = B::parse(half_cycle);
  auto st = section(radius);
  auto tr = start(st);
  B time;
  array<Row4, 8> gradient;
  array<B, 4> times{p, H - p, H + p, 2 * H - p};
  for (int i = 0; i < 4; i++) {
    advance_to(tr, time, times[i]);
    gradient[i] = sensitivity(tr, st);
    cout << "gradient " << i;
    for (int j = 0; j < 4; j++) {
      auto v = gradient[i][j];
      gradient[i + 4][j] = j < 2 ? v : -v;
      cout << " " << v.show(10);
    }
    cout << endl;
  }
  for (int i : {0, 1, 4, 5}) {
    B adj = 2 * gradient[i][0] - 7 * gradient[i][1];
    test(adj < B(-8), "no strict descent on the short window");
    cout << "short " << i << " " << adj.show(11) << endl;
  }
  for (int k = 0; k < 8; k++) {
    Row4 v{};
    int s = 0;
    for (int i = 0; i < 8; i++) {
      int w = weights[k][i];
      test(w >= 0, "weights");
      s += w;
      for (int j = 0; j < 4; j++)
        v[j] = v[j] + gradient[i][j] * w;
    }
    test(s > 0, "empty combination");
    B m = v[k / 2] * (k % 2 ? 1 : -1);
    for (int j = 0; j < 4; j++)
      if (j != k / 2)
        m = m - v[j].upperabs();
    cout << "margin " << k << " " << (m / s).lower().show(14) << endl;
    test(B(969) / 100 < m / s, "insufficient cone");
  }
  cout << "PASS radius 2^-" << n << " steps " << tr.chain.steps << endl;
}
} // namespace
int main(int argc, char **argv) {
  try {
    bits = 224;
    degree = 46;
    variational = 28;
    fraction = .040;
    test(fegetround() == FE_TONEAREST, "rounding");
    auto tr = start(section(B::pow2(-76), true));
    B t;
    advance_to(tr, t, B::parse("4.997"), true);
    cout << "peak localized" << endl;
    prove(argc > 1 ? stoi(argv[1]) : 43);
  } catch (const exception &e) {
    cerr << e.what() << endl;
    return 1;
  }
}
