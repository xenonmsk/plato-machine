// Relative Cartesian propagation. The verifier uses no lifted inverse-distance
// coordinates and no transition matrices from the reference implementation.
#include "../../arb_euler/flow.hpp"
#include <cfenv>
namespace {
int sign(const B &v) { return v.positive() ? 1 : (-v).positive() ? -1 : 0; }
B upper(B v) { return -(-v).lower(); }
B abs(B v) { return maximum(v, -v); }
B min_lower(B a, B b) { return minimum(a, b).lower(); }
B max_upper(B a, B b) { return upper(maximum(a, b)); }

B alpha(const State &z) { return z[0] * z[3] - z[1] * z[2]; }
B rate(const State &z) {
  return z[4] * z[3] - z[5] * z[2] + z[0] * z[7] - z[1] * z[6];
}
B frame(const State &z, int pair, int k) {
  if (pair == 0)
    return z[k] - z[2 + k];
  if (pair == 1)
    return z[k];
  return z[2 + k];
}
B sum_inverse(const State &z) {
  B v;
  for (int j = 0; j < 3; j++)
    v = v + 1 / sqrt(sq(frame(z, j, 0)) + sq(frame(z, j, 1)));
  return v;
}
pair<B, B> derivatives(const State &z) {
  auto f = field(z).f;
  B du, ddu;
  for (int j = 0; j < 3; j++) {
    B x = frame(z, j, 0), y = frame(z, j, 1);
    B u = frame(z, j, 4), v = frame(z, j, 5);
    B a = frame(f, j, 4), b = frame(f, j, 5);
    B d = sq(x) + sq(y), rv = x * u + y * v, cube = 1 / (d * sqrt(d));
    du = du - rv * cube;
    ddu = ddu + cube * (3 * sq(rv) / d - sq(u) - sq(v) - x * a - y * b);
  }
  return {du, ddu};
}
B binding(const State &y) {
  B sqv;
  for (int j = 0; j < 3; j++)
    for (int k = 4; k < 6; k++)
      sqv = sqv + sq(frame(y, j, k));
  return sum_inverse(y) - sqv / 6;
}
int middle(const State &z) {
  auto d = [&](int i) { return sq(frame(z, i, 0)) + sq(frame(z, i, 1)); };
  int label = 0;
  for (int i = 0; i < 3; i++)
    if (d((i + 1) % 3) < d(i) && d((i + 2) % 3) < d(i))
      label = 3 - i;
  test(label != 0, "middle body not separated");
  return label;
}
struct Record {
  int label;
  B lo, hi, slope;
};
struct Monitor {
  vector<Record> events;
  B H, k_upper, k_lower, minimum_projection = 1;
  Triple lift;
  int cuts = 0;
  Series series;
  void point(const B &u) {
    B k = abs(2 * H / u - 1);
    k_lower = maximum(k_lower, k.lower());
  }
  void visit(const State &a, const State &b, const State &z, B h, B elapsed,
             bool first, int depth = 0) {
    auto [du, ddu] = derivatives(z);
    B err = sign(du) ? B(0) : ddu.upperabs() * sq(h) / 8;
    bool possible = sign(alpha(z)) == 0;
    B speed = rate(z);
    const int left = sign(alpha(a)), right = sign(alpha(b));
    test(right && (first ? !left : left != 0), "ambiguous endpoint sign");
    bool changing = first || left != right;
    test(possible || !changing, "lost crossing");
    if (!(err < B::pow2(-58)) || (possible && !sign(speed)) ||
        (changing && !first && !(h < B::pow2(-43)))) {
      test(depth < 55 && ++cuts < 20000, "subdivision limit");
      State m, tail, z0, z1;
      B half = h / 2;
      series.evaluate(a, half, &m, nullptr, false);
      series.evaluate(z, half, &tail, nullptr, true);
      for (int j = 0; j < 8; j++)
        m[j] = m[j].extra(tail[j].upperabs());
      tube(z0, a, (half / 2).extra(half / 2));
      tube(z1, m, (half / 2).extra(half / 2));
      visit(a, m, z0, half, elapsed, first, depth + 1);
      visit(m, b, z1, half, elapsed + half, false, depth + 1);
      return;
    }
    const B l = sum_inverse(a), r = sum_inverse(b);
    point(l);
    point(r);
    bound(min_lower(l, r) - err, max_upper(l, r) + err);
    if (changing) {
      test(sign(speed) == right, "ambiguous crossing");
      events.push_back({middle(z), elapsed.lower(),
                        first ? B(0) : upper(elapsed + h), speed});
    }
  }
  void bound(B lo, B hi) {
    test(lo.positive(), "potential");
    k_upper =
        max_upper(k_upper, maximum(abs(2 * H / lo - 1), abs(2 * H / hi - 1)));
  }
  void turn(const State &a, const State &b, const State &z) {
    for (int i = 0; i < 3; i++) {
      B x = frame(a, i, 0), y = frame(a, i, 1);
      B guard = x * frame(z, i, 0) + y * frame(z, i, 1);
      test(guard.positive(), "angular cut");
      minimum_projection = min_lower(minimum_projection, guard);
      B p = frame(b, i, 0), q = frame(b, i, 1), c = x * p + y * q,
        d = x * q - y * p, r;
      test(c.positive(), "end turn");
      arb_atan2(r.a, d.a, c.a, bits);
      lift[i] = lift[i] + r;
    }
  }
};
State launch(bool eight, const B &a, const B &b, const B &c) {
  if (eight)
    return {-2, 0, -1, 0, 0, 0, -3 * b, -3 * c};
  return {2 * a + b, 0, a + 2 * b, 0, 0, 3 * b * c, 0, -3 * a * c};
}
void arc(bool eight, B a, B b, B c, B T, B radius) {
  State p = launch(eight, a, b, c),
        wide = launch(eight, a, b.extra(radius), c.extra(radius)), ext;
  for (int j = 0; j < 8; j++)
    ext[j] = (wide[j] - p[j]).upperabs();
  Trajectory tr(p, ext);
  Monitor mon;
  mon.H = binding(wide);
  test(mon.H.positive(), "negative total energy required");
  B elapsed;
  B left = T;
  while (true) {
    test(tr.chain.steps < 20000, "steps");
    double proposal = tr.scale();
    test(isfinite(proposal) && proposal > 1e-14, "step underflow");
    bool last = left.approx() < proposal * 1.07;
    B h = last ? left : B::dbl(proposal);
    test(h.positive() && (!last || radius < h), "duration");
    State start = tr.range(), z;
    auto slab = tube(z, start, (h / 2).extra(h / 2));
    tr.step(h);
    State finish = tr.range();
    mon.turn(start, finish, z);
    mon.visit(start, finish, z, h, elapsed, tr.chain.steps == 1);
    elapsed = elapsed + h;
    if (last)
      break;
    left = left - h;
  }
  State box, nominal = tr.range();
  auto final = tube(box, nominal, B(0).extra(radius));
  test(sign(alpha(box)) != 0, "unresolved terminal event");
  B U = sum_inverse(box);
  mon.bound(U.lower(), upper(U));
  mon.turn(nominal, box, box);
  B diam = sqrt(minimum(tr.closest2, final.nearest2)).lower();
  // Change the tangent time from T to a time within radius of T.
  B dt = radius * maximum(B(1), norm(final.g));
  test(2 * dt < B(1), "terminal Jacobian");
  cout << "mesh " << tr.chain.steps << " " << mon.cuts << "\n";
  auto write = [](string name, const auto &values) {
    cout << name;
    for (const auto &v : values)
      cout << " " << v.dump();
    cout << "\n";
  };
  write("launch", wide);
  write("centre", tr.point());
  write("end", box);
  write("field", final.f);
  write("bounds", array<B, 5>{mon.H, diam, mon.minimum_projection, mon.k_lower,
                              mon.k_upper});
  write("angles", mon.lift);
  for (int j = 0; j < 8; j++) {
    State column;
    B size;
    for (int i = 0; i < 8; i++) {
      column[i] = tr.accumulated.get(i, j);
      size = maximum(size, column[i].upperabs());
    }
    for (B &x : column)
      x = x.extra(size * 2 * dt);
    write("column" + to_string(j), column);
  }
  for (const auto &event : mon.events) {
    cout << "event " << event.label << " " << event.lo.dump() << " "
         << event.hi.dump() << " " << event.slope.dump() << "\n";
  }
  cout << "end_of_record\n";
}
} // namespace
int main(int argc, char **argv) {
  try {
    test(fegetround() == FE_TONEAREST && argc == 7,
         "expected case a b c T radius-bits");
    string id = argv[1];
    test(id == "eight" || id == "fourteen", "case");
    int exponent = stoi(argv[6]);
    test(exponent >= 40 && exponent <= 100, "profile");
    bits = 224;
    degree = 48;
    variational = 30;
    fraction = .037;
    arc(id == "eight", B::parse(argv[2]), B::parse(argv[3]), B::parse(argv[4]),
        B::parse(argv[5]), B::pow2(-exponent));
    return 0;
  } catch (const exception &e) {
    cerr << e.what() << "\n";
    return 2;
  }
}
