// Fixed-time state and tangent enclosure over an eight-dimensional box.
// Use precisely the positive-mass ODE, arithmetic and local stepper.
#define main return_proof_entry
#include "../return_proof/kernel.cpp"
#undef main
int main(int argc, char **argv) {
  try {
    test(std::fegetround() == FE_TONEAREST && argc == 8,
         "usage: x y T a b c width");
    bits = 320;
    degree = 108;
    variational = 61;
    fraction = .063;
    int w = stoi(argv[7]);
    test(w >= 90 && w <= 171, "launch width");
    Triple p{B::parse(argv[1]).mid(), B::parse(argv[2]).mid(),
             (B::parse(argv[3]) / 2).mid()};
    B r = B::pow2(-w);
    set_masses(B::parse(argv[4]).extra(B::pow2(-310)),
               B::parse(argv[5]).extra(B::pow2(-310)),
               B::parse(argv[6]).extra(B::pow2(-310)));
    State ext;
    for (auto &x : ext)
      x = r;
    Trajectory tr(launch(p), ext);
    State initial = tr.center;
    B left = p[2], clear(1), speed(1), slope(1), terminal_h;
    for (;;) {
      bool last;
      B h = proposed_step(tr, left, last);
      test(h.positive() && tr.chain.steps < 10000, "step");
      State z;
      auto start = tr.range();
      auto geom = tube(z, start, (h / 2).extra(h / 2));
      if (!last && tr.chain.steps) {
        for (int k = 0;; k++) {
          B c;
          for (int i = 4; i < 8; ++i)
            c = maximum(c, absolute_lower(z[i]));
          if (B::pow2(-36) < c)
            break;
          test(k < 64, "interior step");
          h = h / 2;
          geom = tube(z, start, (h / 2).extra(h / 2));
        }
      }
      clear = minimum(clear, geom.nearest2);
      if (!tr.chain.steps || last) {
        slope = minimum(slope, (-geom.dilation_prime).lower());
        test(slope.positive(), "terminal dilation");
        if (last)
          terminal_h = h;
      } else {
        B component;
        for (int i = 4; i < 8; i++)
          component = maximum(component, absolute_lower(z[i]));
        speed = minimum(speed, component);
        test(speed.positive(), "interior separation");
      }
      Matrix local = advance(tr, start, h, true);
      tr.accumulated = tr.chain.append(local * tr.accumulated_initial());
      if (last)
        break;
      left = left - h;
    }
    auto end = tr.range();
    B dt = B::pow2(34 - w);
    State box;
    auto geom = tube(box, end, B(0).extra(dt));
    clear = minimum(clear, geom.nearest2);
    test(clear.positive() && geom.dilation_prime < B(0), "terminal guard");
    B factor = maximum(B(1), norm(geom.g)) * dt;
    test(factor < B(1) / 2, "duration");
    cout << "section 1 " << tr.chain.steps << " " << w << "\n";
    report("clearance", sqrt(clear).lower());
    report("time", p[2]);
    report("speed", speed);
    report("transverse", slope);
    report("last_duration", terminal_h);
    for (int i = 0; i < 3; i++)
      report(("mass" + to_string(i)).c_str(), masses[i]);
    for (int i = 0; i < 8; i++) {
      report(("start" + to_string(i)).c_str(), initial[i]);
      report(("fixed" + to_string(i)).c_str(), end[i]);
      report(("tube" + to_string(i)).c_str(), box[i]);
      B m;
      for (int j = 0; j < 8; j++)
        m = maximum(m, tr.accumulated.get(j, i).upperabs());
      for (int j = 0; j < 8; j++)
        report(("U" + to_string(j) + to_string(i)).c_str(),
               tr.accumulated.get(j, i).extra(m * 2 * factor));
    }
    cout << "success\n";
  } catch (const exception &e) {
    cerr << e.what() << "\n";
    return 2;
  }
}
