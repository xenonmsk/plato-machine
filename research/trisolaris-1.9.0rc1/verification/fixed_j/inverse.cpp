// Equal inner masses, fixed positive outer mass and J=0.
// Scale away singularities at vanishing mass before solving three real
// equations.
#include "../annuli/jacobi.hpp"
namespace {
struct Flow {
  array<Series1, 8> u;
  array<Gravity, 3> pairs;
  D eps, scale, beta, q, mass;
  Flow(B m, B size) : q(size, 1), mass(m) {
    mass.g[2] = 1;
    eps = q * mass * mass * 8 * (D(2) + mass).inv();
    scale = q * eps * mass * 2;
    beta = eps * eps * eps;
  }
  D y0(const Vec &z) const { return D(1) + z[2] * beta; }
  D y1(const Vec &z) const { return z[3] * scale; }
  void eval(const Vec &ini, B h, int n) {
    for (int j = 0; j < 8; j++)
      u[j][0] = ini[j];
    D e2 = mass * eps * eps / 2;
    for (int k = 0; k < n; k++) {
      D x = u[0][k], y = u[1][k], a = D(k == 0) + beta * u[2][k],
        b = scale * u[3][k];
      auto f = pairs[0].next(k, x, y);
      auto l = pairs[1].next(k, a - eps * x / 2, b - eps * y / 2);
      auto r = pairs[2].next(k, a + eps * x / 2, b + eps * y / 2);
      for (int j = 0; j < 4; j++)
        u[j][k + 1] = u[j + 4][k] * h / (k + 1);
      for (int j = 0; j < 2; j++)
        u[j + 4][k + 1] = (e2 * (l[j] - r[j]) - f[j]) * h / (k + 1);
      u[6][k + 1] = ((mass + D(2)) * (l[0] + r[0]) * (-1) / 4) * h / (k + 1);
      u[7][k + 1] = (mass * eps * (l[1] + r[1]) * (-1)) * h / (k + 1);
    }
  }
  Vec tube(Vec start, B h, bool symmetric = false) {
    Vec enc = start;
    B span = symmetric ? B(0).extra(h) : (h / 2).extra(h / 2);
    for (int it = 0; it < 24; it++) {
      eval(enc, 1, 1);
      bool covered = true;
      for (int i = 0; i < 8; i++)
        for (int j = 0; j <= 3; j++) {
          B guess = start[i].at(j) + span * u[i][1].at(j);
          B &x = enc[i].at(j);
          if (!guess.inside(x)) {
            covered = false;
            B pad = guess.rad() / 4 + B::pow2(12 - bits);
            arb_union(x.a, guess.a, start[i].at(j).a, bits);
            x = x.extra(pad);
          }
        }
      if (covered)
        return enc;
    }
    throw runtime_error("unresolved tube");
  }
};

struct Data {
  Triple f;
  Matrix jac{3};
  B clearance = 2, spin = 2, outer = 2, lift = 2, xside, yside;
  Triple fm; // partial w.r.t. mass
  B angle, shape;
  array<B, 4> shape_gradient;
  void geometry(const Flow &a, const Vec &z, B h) {
    B x = z[0].a, y = z[1].a, s = a.y0(z).a, t = a.y1(z).a;
    B R = sq(x) + sq(y), S = sq(s) + sq(t);
    clearance = minimum(
        clearance,
        minimum(sqrt(R), sqrt(S) - a.eps.a.upperabs() * sqrt(R) / 2).lower());
    B xi = (x * z[5].a - y * z[4].a) / R;
    B eta = (s * z[7].a - z[3].a * a.beta.a * z[6].a) / S;
    spin = minimum(spin, xi.lower());
    outer = minimum(outer, (-eta).lower());
    lift = minimum(lift, minimum(3 - h * xi, B(1) - h * a.scale.a.upperabs() *
                                                        eta.upperabs())
                             .lower());
  }
};

Data eval(Triple params, B mass, int steps, bool exact, int degree) {
  auto [v, q, t] = params;
  Flow a(mass, q);
  D V(v, 0);
  Vec z{1, 0, 0, 0, 0, V, 0, V * (-1)};
  B dt = t.mid() / steps;
  Data result;
  for (int j = 0; j < steps; ++j) {
    Vec rem;
    if (exact) {
      auto tube = a.tube(z, dt);
      result.geometry(a, tube, t);
      a.eval(tube, dt, degree);
      for (int i = 0; i < 8; i++)
        rem[i] = a.u[i][degree];
    }
    a.eval(z, dt, degree - 1);
    for (int i = 0; i < 8; i++) {
      D cur;
      for (int k = 0; k < degree; k++)
        cur = cur + a.u[i][k];
      for (int k = 0; k < 4; k++)
        cur.at(k) =
            exact ? cur.at(k).extra(rem[i].at(k).upperabs()) : cur.at(k).mid();
      z[i] = cur;
    }
  }
  if (exact) {
    z = a.tube(z, t.rad(), true);
    result.geometry(a, z, t);
  }
  a.eval(z, 1, 1);
  auto X = z[0], Y = z[1], A = a.y0(z), Bv = a.y1(z);
  D Q = a.q * (D(2) + a.mass) / 2; // scale^2 / beta
  array<D, 3> f{X * A + Y * Bv, X * z[4] + Y * z[5],
                A * z[6] + Q * z[3] * z[7]};
  array<D, 3> ft{z[4] * A + X * a.beta * z[6] + z[5] * Bv + Y * a.scale * z[7],
                 z[4] * z[4] + z[5] * z[5] + X * a.u[4][1] + Y * a.u[5][1],
                 a.beta * z[6] * z[6] + A * a.u[6][1] +
                     Q * (z[7] * z[7] + z[3] * a.u[7][1])};
  for (int i = 0; i < 3; i++) {
    result.f[i] = f[i].a;
    result.fm[i] = f[i].g[2];
    for (int j = 0; j < 2; j++)
      result.jac.set(i, j, f[i].g[j]);
    result.jac.set(i, 2, ft[i].a);
  }
  result.xside = Y.a * A.a - X.a * Bv.a;
  result.yside = A.a;
  test(A.a.positive(), "outer direction");
  auto T = Bv * A.inv();
  arb_atan(result.angle.a, T.a.a, bits);
  auto u = a.q * a.q * (-16) * (D(2) + a.mass).inv();
  auto shape = u * z[3] * A.inv();
  result.shape = shape.a;
  for (int i = 0; i < 3; i++)
    result.shape_gradient[i + (i == 2)] = shape.g[i];
  result.shape_gradient[2] =
      u.a * (A.a * z[7].a - z[3].a * a.beta.a * z[6].a) / sq(A.a);
  return result;
}

Matrix precondition(Matrix j) {
  Matrix c(3);
  for (int i = 0; i < 3; i++)
    for (int k = 0; k < 3; k++)
      j.set(i, k, j.get(i, k).mid());
  test(arb_mat_inv(c.m, j.m, bits), "singular");
  for (int i = 0; i < 3; i++)
    for (int k = 0; k < 3; k++)
      c.set(i, k, c.get(i, k).mid());
  return c;
}
B product3(const Matrix &c, Triple f, int i) {
  B v;
  for (int k = 0; k < 3; k++)
    v = v + c.get(i, k) * f[k];
  return v;
}

void report(const Data &d, Matrix c) {

  for (int i = 0; i < 3; i++) {
    emit("F" + to_string(i), d.f[i]);
    emit("M" + to_string(i), d.fm[i]);
    for (int j = 0; j < 3; j++) {
      emit("C" + to_string(i) + to_string(j), c.get(i, j));
      emit("D" + to_string(i) + to_string(j), d.jac.get(i, j));
    }
  }
  for (int i = 0; i < 4; i++)
    emit("A" + to_string(i), d.shape_gradient[i]);
  emit("phi", d.angle);
  emit("shape", d.shape);
  emit("xside", d.xside);
  emit("yside", d.yside);
  emit("lift", d.lift);
  emit("clear", d.clearance);
  emit("spin", d.spin);
  emit("outer", d.outer);
}
Triple seed(B m, int cuts, int order) {
  B pi;
  arb_const_pi(pi.a, bits);
  Triple x{1, 1, (pi / 2 / (1 + m * m * m * 8)).mid()};
  for (int pass = 0; pass < 9; pass++) {
    auto y = eval(x, m.mid(), cuts, false, order);
    auto C = precondition(y.jac);
    B step;
    for (int k = 0; k < 3; k++) {
      auto e = product3(C, y.f, k);
      step = maximum(step, e.upperabs());
      x[k] = (x[k] - e).mid();
    }
    if (step.approx() < 1e-35)
      break;
  }
  return x;
}

void wide() {
  B m = (B(13) / 160).extra(B(13) / 160);
  Triple domain{B(1).extra(B(1) / 300), B(1).extra(B(1) / 4),
                B(1540).extra(B(40)) / 1000};
  auto d = eval(domain, m, 42, true, 13);
  report(d, precondition(d.jac));
}

void uniform(int part, int count) {
  B m = B(13) * (2 * part + 1) / (160 * count), rad = B(13) / (160 * count);
  auto x = seed(m, 15, 11);
  auto data = eval(x, m, 30, true, 13);
  Triple cube = x;
  Triple size{B(1) / 2000, B(1) / 50, B(1) / 200};
  for (int i = 0; i < 3; ++i) {
    emit("z" + to_string(i), x[i]);
    emit("f" + to_string(i), data.f[i]);
    cube[i] = x[i].extra(size[i]);
  }
  auto region = eval(cube, m.extra(rad), 32, true, 13);
  report(region, precondition(data.jac));
}

void point(B m, int steps, int power) {
  auto x = seed(m, steps, 22);
  auto data = eval(x, m, steps, true, 22);
  Triple cube = x;
  for (int i = 0; i < 3; ++i) {
    emit("z" + to_string(i), x[i]);
    emit("f" + to_string(i), data.f[i]);
    cube[i] = x[i].extra(B::pow2(-power));
  }
  auto region = eval(cube, m, steps, true, 22);
  report(region, precondition(data.jac));
}

B positive_integer(const string &t) {
  test(!t.empty() && t.size() <= 48 && t[0] != '0' &&
           t.find_first_not_of("0123456789") == string::npos,
       "positive integer");
  return B::parse(t);
}
int number(char *t) {
  int x = stoi(t);
  test(0 <= x && x <= 1000000 && to_string(x) == t, "bad integer");
  return x;
}
} // namespace
int main(int argc, char **argv) {
  try {
    bits = 224;
    cout << "fixed 1";
    for (int j = 1; j < argc; j++)
      cout << " " << argv[j];
    cout << "\n";
    if (argc == 2 && string(argv[1]) == "wide")
      wide();
    else if (argc == 4 && string(argv[1]) == "band") {
      int i = number(argv[2]), n = number(argv[3]);
      test(i < n && n <= 256, "band");
      uniform(i, n);
    } else if (argc == 6 && string(argv[1]) == "point") {
      B n = positive_integer(argv[2]), d = positive_integer(argv[3]);
      int k = number(argv[4]), p = number(argv[5]);
      test(!(13 * d < 80 * n) && k >= 32 && k <= 256 && p >= 64 && p <= 160,
           "parameters");
      point(n / d, k, p);
    } else
      throw runtime_error("expected wide, band i count or point numerator "
                          "denominator steps bits");
    cout << "complete\n";
  } catch (const exception &e) {
    cerr << e.what() << "\n";
    return 2;
  }
}
