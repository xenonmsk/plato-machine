#define TRISOLARIS_WEIGHTED
#include "../arb_euler/flow.hpp"
namespace {
const int a[3] = {0, 1, 4}, b[3] = {2, 3, 6}, sign[3] = {1, 1, -1};
using Input = array<B, 3>;
using Mat = Matrix;

Input residual(const State &z) {
  Input f;
  for (int i = 0; i < 3; i++)
    f[i] = z[a[i]] + z[b[i]] * sign[i];
  return f;
}
Mat reduced(const Mat &p, const State &field, B extra) {
  Mat m(3);
  for (int i = 0; i < 3; i++) {
    for (int k = 0; k < 2; k++) {
      auto column = [&](int j) {
        return ((p.get(j, 4 + k) + p.get(j, 6 + k)) * 3).extra(extra);
      };
      m.set(i, k, column(a[i]) + column(b[i]) * sign[i]);
    }
    m.set(i, 2, field[a[i]] + field[b[i]] * sign[i]);
  }
  return m;
}
Mat preconditioner(const Mat &d) {
  Mat mid(3), inv(3);
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      mid.set(i, j, d.get(i, j).mid());
  test(arb_mat_inv(inv.m, mid.m, bits), "singular derivative");
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      inv.set(i, j, inv.get(i, j).mid());
  return inv;
}
B product(const Mat &a, const Input &f, int i) {
  B v;
  for (int j = 0; j < 3; j++)
    v = v + a.get(i, j) * f[j];
  return v;
}
Input guess(Input in, bool deep) {
  bits = deep ? 292 : 146;
  degree = deep ? 64 : 31;
  variational = deep ? 34 : 20;
  fraction = deep ? .069 : .102;
  Series s;
  for (int iter = 0; iter < 14; iter++) {
    auto [x, y, time] = in;
    Trajectory t(x, y, B(0));
    int steps = 0;
    while (time.positive()) {
      B h(minimum(B::dbl(t.scale()), time));
      test(h.positive() && h.approx() > 1e-12 && ++steps < 500,
           "iteration step");
      State next;
      Tangent d;
      s.evaluate(t.center, h, &next, &d, false);
      Mat m(8);
      for (int i = 0; i < 8; i++) {
        t.center[i] = next[i].mid();
        for (int j = 0; j < 8; j++)
          m.set(i, j,
                (i < 4 && j >= 4   ? d[i][j] * h
                 : i >= 4 && j < 4 ? d[i][j] / h
                                   : d[i][j])
                    .mid());
      }
      Mat step(9);
      arb_mat_one(step.m);
      for (int i = 0; i < 8; i++)
        for (int j = 0; j < 8; j++)
          step.set(i, j, m.get(i, j));
      t.accumulated = step * t.accumulated;
      time = (time - h).mid();
    }
    Input f = residual(t.center);
    Mat c = preconditioner(reduced(t.accumulated, field(t.center).f, 0));
    double norm = 0;
    for (int j = 0; j < 3; j++) {
      B v = product(c, f, j);
      norm = max(norm, abs(v.approx()));
      in[j] = (in[j] - v).mid();
    }
    if (norm < (deep ? 1e-49 : 1e-25))
      return in;
  }
  throw runtime_error("unconverged");
}
} // namespace
namespace {
B cross(const State &z) { return z[0] * z[3] - z[1] * z[2]; }
int sg(const B &x) { return x.positive() ? 1 : (-x).positive() ? -1 : 0; }
struct Arc {
  int area = 0, motion = 0, middle = 0;
  string word;
  B rest, transverse, angle, derivative, low, high;
  int slabs = 0;
  Arc() : rest(100), transverse(100), angle(100) {}
  void include(const State &z, const B &h) {
    slabs++;
    B speed;
    for (int i = 4; i < 8; i++)
      speed = maximum(speed, absolute_lower(z[i]));
    rest = minimum(rest, speed);
    test(rest.positive(), "rest not excluded");
    B m = masses[2];
    B density = 1 / sqrt(sq(z[0]) + sq(z[1])) + 1 / sqrt(sq(z[2]) + sq(z[3])) +
                (sq(z[4] + z[6]) + sq(z[5] + z[7])) / (2 * sq(m + 2));
    derivative = derivative + density * h;
    B c = cross(z);
    int side = sg(c);
    if (side) {
      if (motion) {
        if (area == 0)
          test(word.size() == 1, "initial");
        else
          test(area == -motion, "incoming sign");
        test(side == motion, "outgoing sign");
        motion = 0;
      } else
        test(area == side, "undetected sign change");
      area = side;
    } else {
      B slope = z[0] * z[7] + z[4] * z[3] - z[1] * z[6] - z[5] * z[2];
      int direction = sg(slope);
      test(direction != 0, "tangent");
      transverse = minimum(transverse, absolute_lower(slope));
      B ab = z[0] * z[2] + z[1] * z[3];
      B dot[3] = {sq(z[0]) + sq(z[1]) - ab, sq(z[2]) + sq(z[3]) - ab, ab};
      int label = 0;
      for (int j = 0; j < 3; j++)
        if ((-dot[j]).positive()) {
          label = j + 1;
          angle = minimum(angle, absolute_lower(dot[j]));
        }
      test(label != 0, "unresolved middle body");
      if (motion)
        test(motion == direction && label == middle, "inconsistent crossing");
      else {
        motion = direction;
        middle = label;
        word += '0' + label;
      }
    }
  }
};
void emit(string key, B x) {
  test(arb_is_finite(x.a), "nonfinite");
  cout << key << " " << x.dump() << "\n";
}
void linear(const Trajectory &t, const B &d) {
  Mat u(8), omega(8), inv(8), jt(8), rev(8);
  auto m = masses[2];
  for (int j = 0; j < 8; j++) {
    B col;
    for (int i = 0; i < 8; i++)
      col = maximum(col, t.accumulated.get(i, j).upperabs());
    for (int i = 0; i < 8; i++)
      u.set(i, j, t.accumulated.get(i, j).extra(2 * d * col));
    rev.set(j, j ^ 2, j < 4 ? -1 : 1);
  }
  for (int i = 0; i < 4; i++)
    for (int j = 0; j < 4; j++)
      if (i % 2 == j % 2) {
        B g = (i == j ? m + 1 : B(-1)) / (2 + m);
        B k = (i == j ? m + 1 : B(1)) / m;
        omega.set(i, j + 4, g);
        omega.set(i + 4, j, -g);
        inv.set(i, j + 4, -k);
        inv.set(i + 4, j, k);
      }
  arb_mat_transpose(jt.m, u.m);
  auto v = inv * jt * omega;
  auto c = v * u;
  for (int i = 0; i < 8; i++)
    for (int j = 0; j < 8; j++)
      test((c.get(i, j) - int(i == j)).has_zero(), "symplectic consistency");
  auto p = rev * v * rev * u;
  auto q = p * p;
  B s, r;
  arb_mat_trace(s.a, p.m, bits);
  arb_mat_trace(r.a, q.m, bits);
  emit("trace", s);
  emit("trace2", r);
}
void verify(Input in, int radius, int width) {
  B rad = B::pow2(-radius);
  B vx = in[0].mid(), vy = in[1].mid(), time = in[2].mid();
  test((vx - rad).positive() && (vy - rad).positive() &&
           (time - rad).positive(),
       "outside chart");
  auto m = masses[2];
  B energy = 2 * m + B(1) / 2 -
             9 * m * (sq(vx.extra(rad)) + sq(vy.extra(rad))) / (m + 2);
  test(energy.positive(), "unbound");
  Trajectory orbit(vx, vy, rad);
  B remain = time;
  Arc events;
  while (true) {
    double dt = orbit.scale();
    test(dt > 1e-8 && orbit.chain.steps < 1200, "step underflow");
    bool last = remain.approx() < 1.2 * dt;
    auto h = last ? remain : B::dbl(dt);
    test(h.positive(), "nonpositive step");
    State z;
    tube(z, orbit.range(), (h / 2).extra(h / 2));
    events.include(z, h);
    orbit.step(h);
    if (last)
      break;
    remain = remain - h;
  }
  State z;
  auto terminal = tube(z, orbit.range(), B(0).extra(rad));
  orbit.guard(terminal, z);
  events.include(z, B(0).extra(rad));
  test(events.middle == 3 && events.motion == -events.area &&
           events.word.size() == 4,
       "wrong terminal word");
  test(events.word == "3123" || events.word == "3213", "wrong itinerary");
  test(absolute_lower(z[0]).positive(), "angular elimination");
  auto slope = maximum(B(1), norm(terminal.g));
  B d = slope * rad;
  test(d < B(1) / 2, "terminal time");
  B col;
  for (int i = 0; i < 8; i++)
    for (int j = 0; j < 2; j++)
      col = maximum(col, orbit.deriv(i, j).upperabs());
  auto df = reduced(orbit.accumulated, terminal.f, d * 2 * col);
  auto c = preconditioner(df);
  auto err = c * df;
  for (int i = 0; i < 3; i++)
    err.set(i, i, err.get(i, i) - 1);
  auto resid = residual(orbit.point());
  auto q = row_norm(err);
  B defect;
  for (int i = 0; i < 3; i++)
    defect = maximum(defect, product(c, resid, i).upperabs());
  test(q + defect / rad < 1, "shooting failed");
  cout << "eight 1 " << radius << " " << width << " " << events.word << " "
       << orbit.chain.steps << "\n";
  emit("mass", m);
  emit("x", vx);
  emit("y", vy);
  emit("t", time);
  emit("energy", energy);
  emit("time", 2 * time.extra(rad) * energy * sqrt(energy));
  emit("derivative", events.derivative * sqrt(energy));
  emit("gap2", orbit.closest2);
  emit("rest", events.rest);
  emit("transverse", events.transverse);
  emit("angle", events.angle);
  emit("lever", absolute_lower(z[0]));
  emit("q", q);
  emit("defect", defect);
  for (int i = 0; i < 3; i++) {
    emit("F" + to_string(i), resid[i]);
    for (int j = 0; j < 3; j++) {
      emit("J" + to_string(i) + to_string(j), df.get(i, j));
      emit("C" + to_string(i) + to_string(j), c.get(i, j));
    }
  }
  linear(orbit, d);
  cout << "success\n";
}
} // namespace
#ifndef FOLD_KERNEL
int main(int argc, char **argv) {
  try {
    test(argc == 5 || argc == 7 || (argc == 6 && string(argv[5]) == "deep"),
         "mass vx vy half [deep | radius mass-width]");
    bits = 320;
    auto m = B::parse(argv[1]);
    Input in = {B::parse(argv[2]), B::parse(argv[3]), B::parse(argv[4])};
    if (argc <= 6) {
      set_masses(1, 1, m);
      Input x = guess(in, argc == 6);
      for (auto &v : x)
        cout << v.show(argc == 6 ? 72 : 32) << "\n";
    } else {
      int rad = stoi(argv[5]), wid = stoi(argv[6]);
      test(rad >= 10 && rad <= 172 && wid >= 0 && wid <= 160,
           "invalid profile");
      set_masses(1, 1, wid ? m.extra(B::pow2(-wid)) : m);
      degree = rad > 87 ? 80 : 40;
      variational = rad > 87 ? 45 : 26;
      fraction = rad > 87 ? .066 : .08;
      verify(in, rad, wid);
    }
  } catch (exception &e) {
    cerr << e.what() << "\n";
    return 2;
  }
}
#endif
