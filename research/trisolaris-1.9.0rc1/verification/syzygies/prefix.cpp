// Ordered transverse syzygies over a continuum of release triangles.
// Separate executable. Physical labels are never sorted or permuted.
#define TRISOLARIS_WEIGHTED
#include "../arb_euler/flow.hpp"

namespace {
using namespace std;

// r=q1-q3, s=q2-q3. det(r,s) is twice the signed area.
B area(const State &y) { return y[0] * y[3] - y[1] * y[2]; }
B rate(const State &y) {
  return y[4] * y[3] - y[5] * y[2] + y[0] * y[7] - y[1] * y[6];
}
int sign(const B &x) { return x.positive() ? 1 : (-x).positive() ? -1 : 0; }

B dot(const Pair &x, const Pair &y) { return x[0] * y[0] + x[1] * y[1]; }
Pair sub(const Pair &x, const Pair &y) { return {x[0] - y[0], x[1] - y[1]}; }
Pair scale(const Pair &x, const B &c) { return {x[0] * c, x[1] * c}; }

// At a simple collinearity exactly one of these three quantities is positive.
// It is the negative dot product of the edges leaving the middle vertex.
pair<int, B> middle(const State &y) {
  const Pair r{y[0], y[1]}, s{y[2], y[3]};
  const Triple tests{dot(sub(s, r), r), dot(sub(r, s), s), -dot(r, s)};
  int found = -1;
  for (int i = 0; i < 3; i++)
    if (tests[i].positive()) {
      test(found < 0, "conflicting labels");
      found = i;
    }
  test(found >= 0, "middle body unresolved");
  return {found + 1, tests[found].lower()};
}

B enclosed(const B &x, const B &y) {
  B r;
  test(arb_intersection(r.a, x.a, y.a, bits), "disjoint enclosures");
  return r;
}

B span(const B &t) {
  B r;
  arb_union(r.a, t.a, B(0).a, bits);
  return r;
}

// Reintegrate from the input box to one fixed interior time using the
// original Picard tube for the Lagrange remainder. No interpolation oracle.
State value(Series &series, const State &in, const State &tube, const B &t) {
  State z, tail;
  series.evaluate(in, t, &z, nullptr, false);
  series.evaluate(tube, t, &tail, nullptr, true);
  for (int i = 0; i < 8; i++) {
    z[i] = z[i].extra(tail[i].upperabs());
    test(arb_is_finite(z[i].a), "unbounded interior value");
  }
  return z;
}

struct Crossing {
  B time, slope, margin, qx, qy, inertia;
  int label;
};

Crossing isolate(Series &series, const State &initial, State z, const B &h,
                 const B &t, const B &U) {
  B root = (h / 2).extra(h / 2);
  const State whole = z;
  // The endpoint signs and monotone area test prove existence and
  // uniqueness before this contraction. The zeros need not occur at a
  // common time. The contraction encloses their union.
  for (int k = 0; k < 7; k++) {
    const B c = root.mid();
    // The midpoint must be inside the original tube's time domain as
    // well as all of the narrower ones used by the Newton step.
    if (!(c.positive() && c < h))
      break;
    // An intersection of Arb balls can round outward. To avoid
    // relying on a reduced time window, enclose the slope over the
    // convex hull of each possible zero and the new midpoint.
    State p = value(series, initial, whole, c);
    State enclosure;
    tube(enclosure, p, span(root - c));
    for (int i = 0; i < 8; i++)
      z[i] = enclosed(whole[i], enclosure[i]);
    B der = rate(z);
    test(sign(der) != 0, "transversality lost");
    root = enclosed(root, c - area(p) / der);
    State w;
    tube(w, p, span(root - c));
    for (int i = 0; i < 8; i++)
      z[i] = enclosed(whole[i], w[i]);
  }
  test(area(z).has_zero(), "zero lost while contracting");
  const auto [label, margin] = middle(z);
  const auto &[a, b, c] = masses;
  const Pair r{z[0], z[1]}, s{z[2], z[3]};
  auto J = scale(sub(s, r), sqrt(a * b / (a + b)));
  auto K = scale(sub(scale(r, -a), scale(s, b)),
                 sqrt((a + b) * c / (a + b + c)) / (a + b));
  B scale2 = sq(U);
  B u = dot(J, J), v = dot(K, K);
  B x = scale2 * (u - v), y = scale2 * dot(J, K) * 2;
  B inertia = scale2 * (u + v);
  test(inertia.positive() && (sq(x) + sq(y) - sq(inertia)).has_zero(),
       "collinear geometry");
  return {t + root, absolute_lower(rate(z)), margin, x, y, inertia, label};
}

// Evolve a step with the same normalized variational remainder as the
// general Arb solver. Unlike a brake test, this calculation starts at rest.
// A zero of speed is not a stopping condition here.
struct Track : Trajectory {
  Track(const State &y, const State &radii) : Trajectory(y, radii) {}
  void advance(const State &box, const State &z, const Geometry &geom,
               const B &h) {
    test(sq(h) * norm(geom.g) < B(1), "step norm limit");
    State p, err;
    Tangent j, tail;
    series.evaluate(center, h, &p, nullptr, false);
    series.evaluate(box, h, nullptr, &j, false);
    series.evaluate(z, h, &err, &tail, true);
    Matrix next;
    next.set(8, 8, B(1));
    for (int i = 0; i < 8; i++) {
      B growth;
      for (int k = 0; k < 8; k++)
        growth = growth + tail[i][k].upperabs();
      for (int k = 0; k < 8; k++) {
        B x = j[i][k].extra(growth * 3);
        if (i < 4 && k >= 4)
          x = x * h;
        if (i >= 4 && k < 4)
          x = x / h;
        next.set(i, k, x);
      }
      center[i] = p[i].mid();
      next.set(i, 8, B(0).extra(p[i].rad() + err[i].upperabs()));
    }
    accumulated = chain.append(next * accumulated_initial());
    for (int i = 0; i < 8; i++)
      test(arb_is_finite(center[i].a), "nonfinite state");
  }
};

void emit(const char *key, const B &x) {
  test(arb_is_finite(x.a), "invalid bound");
  cout << key << " " << x.dump() << "\n";
}
void run(const B &x, const B &y, const B &half, int count) {
  test((y - half).positive(), "positive orientation required");
  const auto &[a, b, c] = masses;
  State initial{-B(1) / 2 - x, -y, B(1) / 2 - x, -y, 0, 0, 0, 0};
  State radii{half, half, half, half, 0, 0, 0, 0};
  Track tr(initial, radii);
  auto box = tr.range();
  B U = a * b + a * c / sqrt(sq(box[0]) + sq(box[1])) +
        b * c / sqrt(sq(box[2]) + sq(box[3]));
  test(U.positive() && area(box).positive(), "uncertain initial triangle");
  emit("potential", U);
  B min2, t;
  int side = 1, changes = 0;
  for (int j = 0; j < 30000; j++) {
    B h = B::dbl(tr.scale());
    test(arb_is_finite(h.a) && h.positive(), "step underflow");
    State start = tr.range(), tube_box;
    Geometry geom;
    int cuts = 0;
    for (;;) {
      geom = tube(tube_box, start, (h / 2).extra(h / 2));
      if (sign(area(tube_box)) || sign(rate(tube_box)))
        break;
      test(++cuts <= 35, "area and slope both unresolved");
      h = h / 2;
    }
    tr.advance(start, tube_box, geom, h);
    min2 = j ? minimum(min2, geom.nearest2) : geom.nearest2;
    State post = tr.range();
    for (const auto &v : post)
      test(arb_is_finite(v.a), "nonfinite step");
    int after = sign(area(post));
    test(after, "uncertain endpoint sign");
    if (!sign(area(tube_box))) {
      const int slope = sign(rate(tube_box));
      test(slope, "uncertain slope");
      if (after != side) {
        test(after == slope, "wrong crossing direction");
        auto event = isolate(tr.series, start, tube_box, h, t, U);
        test(event.slope.positive(), "nontransverse root");
        cout << "crossing " << event.label << " " << j + 1 << "\n";
        emit("time", event.time);
        emit("slope", event.slope);
        emit("margin", event.margin);
        emit("x", event.qx);
        emit("y", event.qy);
        emit("I", event.inertia);
        if (++changes == count) {
          emit("clearance", sqrt(min2).lower());
          cout << "success\n";
          return;
        }
      }
    } else
      test(after == side, "unexpected sign change");
    t = t + h;
    side = after;
  }
  throw runtime_error("step budget");
}
} // namespace
int main(int argc, char **argv) {
  try {
    test(argc == 11, "usage: prefix x y mass1 mass2 mass3 box_bits count scale "
                     "profile mass_bits");
    const int profile = stoi(argv[9]);
    test(profile >= 0 && profile <= 2, "profile must be 0, 1 or 2");
    bits = profile == 2 ? 320 : profile ? 232 : 176;
    degree = profile == 2 ? 72 : profile ? 52 : 38;
    variational = profile == 2 ? 48 : profile ? 34 : 25;
    fraction = stod(argv[8]);
    const int n = stoi(argv[6]), count = stoi(argv[7]);
    test(n >= 4 && n <= 180 && count >= 1 && count <= 64 && fraction >= .01 &&
             fraction <= .085,
         "outside profile");
    int mb = stoi(argv[10]);
    test(mb == 0 || (mb >= 4 && mb <= 180), "mass radius");
    B dm = mb ? B::pow2(-mb) : B(0);
    set_masses(B::parse(argv[3]).extra(dm), B::parse(argv[4]).extra(dm),
               B::parse(argv[5]).extra(dm));
    run(B::parse(argv[1]), B::parse(argv[2]), B::pow2(-n), count);
  } catch (const exception &e) {
    cerr << "inconclusive: " << e.what() << "\n";
    return 2;
  }
}
