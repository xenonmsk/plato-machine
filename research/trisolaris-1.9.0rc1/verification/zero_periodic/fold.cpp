// Second variational equations of a time-normalized half orbit.
#define FOLD_KERNEL
#include "shooting.cpp"
namespace {
constexpr int N = 36;
constexpr int sizeJet = 15;
int c2(int i, int j) {
  if (i > j)
    swap(i, j);
  return 5 + (j * (j + 1)) / 2 + i;
}
struct J {
  array<B, sizeJet> v;
  J() = default;
  J(B b) { v[0] = b; }
  J(B b, int i) {
    v[0] = b;
    v[i + 1] = 1;
  }
  void muladd(const J &a, const J &b) {
    auto add = [&](int k, int x, int y) {
      arb_addmul(v[k].a, a.v[x].a, b.v[y].a, bits);
    };
    add(0, 0, 0);
    for (int i = 1; i < sizeJet; i++) {
      add(i, i, 0);
      add(i, 0, i);
    }
    for (int j = 0; j < 4; j++)
      for (int i = 0; i <= j; i++) {
        int k = c2(i, j);
        add(k, i + 1, j + 1);
        add(k, j + 1, i + 1);
      }
  }
  J operator*(const J &b) const {
    J t;
    t.muladd(*this, b);
    return t;
  }
  J operator*(const int b) const {
    J t;
    for (int k = 0; k < sizeJet; k++)
      t.v[k] = v[k] * b;
    return t;
  }
  J operator/(const int b) const {
    J t;
    for (int k = 0; k < sizeJet; k++)
      t.v[k] = v[k] / b;
    return t;
  }
  J operator+(const J &b) const {
    J t;
    for (int k = 0; k < sizeJet; k++)
      t.v[k] = v[k] + b.v[k];
    return t;
  }
  J operator-(const J &b) const {
    J t;
    for (int k = 0; k < sizeJet; k++)
      t.v[k] = v[k] - b.v[k];
    return t;
  }
  J invpower(int p) const {
    const B &a = v[0];
    B inv = 1 / a, val = p == 2 ? inv : inv / sqrt(a), df = -val * p * inv / 2,
      d2 = -df * (p + 2) * inv / 2;
    J u(val);
    for (int i = 1; i < sizeJet; i++)
      u.v[i] = df * v[i];
    for (int j = 0; j < 4; j++)
      for (int i = 0; i <= j; i++) {
        int k = c2(i, j);
        u.v[k] = u.v[k] + d2 * v[i + 1] * v[j + 1];
      }
    return u;
  }
};
using Jet = array<J, 8>;
using Seq = array<J, N + 1>;
struct Force {
  Seq x, y, d, w;
  J inverse;
  array<J, 2> push(const J &u, const J &v, int k) {
    x[k] = u;
    y[k] = v;
    d[k] = J();
    for (int i = 0; i <= k; i++) {
      d[k].muladd(x[i], x[k - i]);
      d[k].muladd(y[i], y[k - i]);
    }
    if (k == 0) {
      inverse = d[0].invpower(2);
      w[0] = d[0].invpower(3);
    } else {
      J sum;
      for (int i = 1; i <= k; i++)
        sum.muladd(d[i] * (-2 * k - i), w[k - i]);
      w[k] = inverse * sum / (2 * k);
    }
    J a, b;
    for (int i = 0; i <= k; i++) {
      a.muladd(w[i], x[k - i]);
      b.muladd(w[i], y[k - i]);
    }
    return {a, b};
  }
};
struct Integrator {
  J mass, h;
  array<Force, 3> pairs;
  array<Jet, N + 1> u;
  void evaluate(const Jet &z, int n) {
    u[0] = z;
    for (int k = 0; k < n; k++) {
      auto &p = u[k];
      auto r = pairs[0].push(p[0], p[1], k);
      auto s = pairs[1].push(p[2], p[3], k);
      auto q = pairs[2].push(p[0] - p[2], p[1] - p[3], k);
      for (int j = 0; j < 4; j++)
        u[k + 1][j] = p[4 + j] * h / (k + 1);
      for (int j = 0; j < 2; j++) {
        auto common = r[j] + s[j];
        u[k + 1][j + 4] = (common + r[j] * mass + q[j]) * h / (-k - 1);
        u[k + 1][j + 6] = (common + s[j] * mass - q[j]) * h / (-k - 1);
      }
    }
  }
  Jet tubeStep(const Jet &z) {
    Jet box = z;
    B segment = (B(1) / 2).extra(B(1) / 2);
    for (int t = 0; t < 36; t++) {
      evaluate(box, 1);
      bool good = true;
      for (int j = 0; j < 8; j++)
        for (int k = 0; k < sizeJet; k++) {
          B guess = z[j].v[k] + u[1][j].v[k] * segment;
          B &x = box[j].v[k];
          if (!guess.inside(x)) {
            x = guess.extra(guess.rad() / 4 + B::pow2(10 - bits));
            good = false;
          }
        }
      if (good)
        return box;
    }
    throw runtime_error("jet tube");
  }
};
struct Fold {
  array<B, 4> f;
  Matrix jac{4};
  B gap2 = B(100), lever;
  Jet endpoint;
  Arc events;
};
using Quad = array<B, 4>;
Fold estimate(Quad z, int steps, int order, bool validated) {
  Fold out;
  auto [x, y, m, t] = z;
  test(m.positive() && t.positive() && x.positive() && y.positive(),
       "physical");
  set_masses(1, 1, m);
  J X = J(x, 0) * 3, Y = J(y, 1) * 3;
  Jet a0 = {B(-1), B(0), B(1), B(0), X, Y, X, Y};
  Integrator flow;
  flow.mass = J(m, 2);
  flow.h = J(t, 3) / steps;
  for (int j = 0; j < steps; j++) {
    Jet last;
    if (validated) {
      auto enc = flow.tubeStep(a0);
      State tube;
      for (int i = 0; i < 8; i++)
        tube[i] = enc[i].v[0];
      out.events.include(tube, t / steps);
      out.gap2 = minimum(out.gap2, field(tube).nearest2);
      flow.evaluate(enc, order);
      last = flow.u[order];
    }
    flow.evaluate(a0, order - 1);
    for (int i = 0; i < 8; i++)
      for (int l = 0; l < sizeJet; l++) {
        auto &x0 = a0[i].v[l];
        for (int k = 1; k < order; k++)
          x0 = x0 + flow.u[k][i].v[l];
        x0 = validated ? x0.extra(last[i].v[l].upperabs()) : x0.mid();
      }
  }
  out.endpoint = a0;
  out.lever = absolute_lower(a0[0].v[0]);
  if (validated) {
    test(out.lever.positive() && out.gap2.positive(), "fold endpoint");
    test(out.events.word == "3123" && out.events.motion == -out.events.area,
         "fold itinerary");
  }
  array<J, 3> F{a0[0] + a0[2], a0[1] + a0[3], a0[4] - a0[6]};
  for (int i = 0; i < 3; i++) {
    out.f[i] = F[i].v[0];
    for (int j = 0; j < 4; j++)
      out.jac.set(i, j, F[i].v[1 + j]);
  }
  int idx[3] = {0, 1, 3};
  for (int j = 0; j < 3; j++)
    for (int sgn : {1, -1}) {
      int p[3] = {idx[j], idx[(j + 3 + sgn) % 3], idx[(j + 3 - sgn) % 3]};
      B prod(1);
      for (int i = 0; i < 3; i++)
        prod = prod * F[i].v[1 + p[i]];
      out.f[3] = out.f[3] + prod * sgn;
      for (int v = 0; v < 4; v++)
        for (int l = 0; l < 3; l++) {
          B term(1);
          for (int i = 0; i < 3; i++)
            term = term * F[i].v[l == i ? c2(v, p[i]) : 1 + p[i]];
          out.jac.set(3, v, out.jac.get(3, v) + term * sgn);
        }
    }
  return out;
}
Mat pinv(const Mat &a) {
  Mat c(4), mid(4);
  for (int i = 0; i < 4; i++)
    for (int j = 0; j < 4; j++)
      mid.set(i, j, a.get(i, j).mid());
  test(arb_mat_inv(c.m, mid.m, bits), "singular fold");
  for (int i = 0; i < 4; i++)
    for (int j = 0; j < 4; j++)
      c.set(i, j, c.get(i, j).mid());
  return c;
}
int mainx(int argc, char **argv) {
  test(argc == 9, "x y m t steps order radius iterations");
  Quad v;
  bits = 224;
  for (int i = 0; i < 4; i++)
    v[i] = B::parse(argv[1 + i]).mid();
  int steps = stoi(argv[5]), order = stoi(argv[6]), r = stoi(argv[7]),
      iter = stoi(argv[8]);
  test(steps > 0 && steps <= 512 && order > 1 && order <= N && r >= 0 &&
           r <= 120 && iter >= 0 && iter <= 10,
       "profile");
  for (int k = 0; k < iter; k++) {
    auto a = estimate(v, steps, order, false);
    auto c = pinv(a.jac);
    for (int i = 0; i < 4; i++) {
      for (int j = 0; j < 4; j++)
        v[i] = v[i] - c.get(i, j) * a.f[j];
      v[i] = v[i].mid();
      cout << v[i].show(41) << " ";
    }
    cout << endl;
  }
  if (!r)
    return 0;
  B rad = B::pow2(-r);
  auto a = estimate(v, steps, order, true);
  auto C = pinv(a.jac);
  Quad w = v;
  for (auto &x : w)
    x = x.extra(rad);
  auto box = estimate(w, steps, order, true);
  auto matrix = C * box.jac;
  B bound;
  cout << "fold 1 " << steps << " " << order << " " << r << " "
       << box.events.word << "\n";
  for (int i = 0; i < 4; i++) {
    B defect, sum;
    emit("x" + to_string(i), v[i]);
    emit("F" + to_string(i), a.f[i]);
    for (int j = 0; j < 4; j++) {
      emit("C" + to_string(i) + to_string(j), C.get(i, j));
      emit("J" + to_string(i) + to_string(j), box.jac.get(i, j));
      defect = defect + C.get(i, j) * a.f[j];
      sum = sum + (matrix.get(i, j) - int(i == j)).upperabs();
    }
    bound = maximum(bound, sum + defect.upperabs() / rad);
  }
  emit("gap2", box.gap2);
  emit("rest", box.events.rest);
  emit("transverse", box.events.transverse);
  emit("angle", box.events.angle);
  emit("lever", box.lever);
  if (steps == 96)
    for (int i = 0; i < 8; i++)
      for (int j = 0; j < 5; j++)
        emit("Z" + to_string(i) + to_string(j), box.endpoint[i].v[j]);
  emit("bound", bound);
  test(bound < 1, "fold inclusion");
  cout << "success\n";
  return 0;
}
} // namespace
int main(int argc, char **argv) {
  try {
    return mainx(argc, argv);
  } catch (exception &e) {
    cerr << e.what() << "\n";
    return 2;
  }
}
