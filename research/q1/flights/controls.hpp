// Optional tests run only after all eight shots and all gluing checks.
// The actual family is read-only here.
template <class F> void rejects(const string &label, F test) {
  try {
    test();
  } catch (const runtime_error &) {
    cout << "  rejected " << label << "\n";
    return;
  }
  throw runtime_error("unexpected acceptance: " + label);
}

// An exactly soluble moving section with dD/dsigma = -4.
// The incoming differential maps to the first four coordinates.
// The next stage has rows B, so delta sigma = B[2] delta x / 4.
// The example distinguishes the sign and the factor in that correction.
void affine_event_test() {
  vector<double> data(16 * 20), extra(263);
  auto point = [](double *out, double x) { out[0] = out[1] = x; };
  for (int i = 0; i < 4; i++)
    point(&data[20 * i + 2 + 2 * i], 1);
  const int B[5][4] = {{1, 2, 0, 3}, {2, 0, 1, -4}, {3, -1, 2, 0}, {0, 4, 2, 1}, {1, 2, -2, -1}};
  const int h[5] = {1, -2, -4, 3, 4};
  for (int i = 0; i < 5; i++) {
    for (int j = 0; j < 4; j++)
      point(&data[20 * (8 + i) + 2 + 2 * j], B[i][j]);
    point(&extra[20 * i + 2 + 2 * i], 1);
    point(&extra[100 + 20 * i], h[i]);
  }
  auto result = passage(2, data, extra);
  for (int i = 0; i < 4; i++)
    for (int j = 0; j < 4; j++) {
      int k = i + (i >= 2);
      double expected = B[k][j] + h[k] * B[2][j] * .25;
      I v = result.matrix[i][j];
      need(v.l <= expected && expected <= v.r && v.r - v.l < 0x1p-36, "affine event correction");
    }
  cout << "  checked affine event correction\n";
  point(&extra[140], 4);
  rejects("opposite event direction", [&] { passage(2, data, extra); });
  point(&extra[140], 0);
  rejects("tangent event", [&] { passage(2, data, extra); });
}
void negative_controls(const Family &arcs) {
  cout << "controls\n";
  affine_event_test();
  rejects("non-nearest rounding", [] {
    if (fesetround(FE_DOWNWARD) != 0)
      throw logic_error("test requires FE_DOWNWARD");
    check_mode();
  });
  need(fesetround(FE_TONEAREST) == 0, "restore rounding");
  check_mode();
  rejects("zero-containing divisor", [] { recip(I(-1, 1)); });
  rejects("zero touching root", [] { sqt(I(0, 1)); });
  rejects("ambiguous middle body", [] {
    X x{};
    x.z.x = 1;
    x.u.x = .5;
    Monitor::middle(x, 0);
  });
  rejects("wrong middle sequence", [] { packet(1, 1, "3232132"); });
  rejects("wrong chart", [] { packet(0, 1, "3232132"); });
  rejects("slow end at threshold", [] {
    Cart c{};
    c.p[0].x = 0x1p-5;
    Monitor{}.speeds(c, true);
  });
  rejects("fast interior at threshold", [] {
    Cart c{};
    c.p[1].y = -0x1p-8;
    Monitor{}.speeds(c, false);
  });
  const auto &p = arcs[0][0][0];
  rejects("swapped time bounds", [&] {
    auto t = p.b;
    swap(t.earliest, t.latest);
    clock_bounds(t, 0);
  });
  rejects("wrong time window", [&] { clock_bounds(p.b, 1); });
  rejects("insufficient clearance", [&] {
    auto t = p.b;
    t.clear = 0;
    clock_bounds(t, 0);
  });
  rejects("negative curvature", [&] {
    auto t = p;
    t.b.slope[2][2] = -t.b.slope[2][2];
    curvature(t);
  });
  rejects("asymmetric slopes", [&] {
    auto t = p;
    t.b.slope[1][0] = I(0);
    curvature(t);
  });
  rejects("lost face sign", [&] {
    auto t = p;
    t.b.center[2] = I(1);
    Faces{}.test(t, 2);
  });
  rejects("displaced shared shape", [&] {
    auto t = p;
    t.u.a[0] = UP(t.u.a[0]);
    coincide(t.u, p.u, 0);
  });
  for (int s : {0, 1})
    for (int a : {0, 1}) {
      const auto &x = arcs[s][a][0];
      const auto &y = arcs[s][a][1];
      rejects("reversed spectral pair " + to_string(s) + to_string(a),
              [&] { spectrum_check(y.u, y.b, x.u, x.b); });
    }
  check_exceptions();
}
