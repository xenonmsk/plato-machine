// Validate all eight labelled X-to-Y shooting witnesses as a single family.
#include "proof.hpp"
namespace {
#include "spectrum.hpp"

struct Port {
  Arc u;
  Bound b;
};
using Family = array<array<array<Port, 2>, 2>, 2>;

Arc parse(const string &file, istream &reference, int s, int a, int b) {
  Arc z{};
  ifstream in(file);
  in.imbue(locale::classic());
  in >> z.n >> z.split >> z.order >> z.turn;
  need(in && z.n == 123 && z.order == 21 && z.order <= P && z.split == (s ? 20 : 12) &&
           z.turn == (s ? 1 : 4),
       "header");
  z.symbol = s;
  z.same = a;
  z.other = b;
  int m = z.n * 8 + 5;
  z.cfg.assign(10 * z.n, 0);
  z.x.assign(m, 0);
  z.r.assign(m, 0);
  // Check every floating token against the bit pattern reconstructed
  // independently by integer arithmetic in the driver.
  auto read = [&](double &x) {
    uint64_t word;
    need((in >> x) && (reference >> word) && isfinite(x) && bits(x) == word, "input number");
  };
  for (double &v : z.a)
    read(v);
  for (double &v : z.w)
    read(v);
  for (int j = 0; j < z.n; j++) {
    read(z.cfg[10 * j]);
    read(z.cfg[10 * j + 1]);
    for (int i = 0; i < 8; i++)
      read(z.x[8 * j + i]);
    for (int i = 0; i < 8; i++)
      read(z.r[8 * j + i]);
  }
  for (int i = m - 5; i < m; i++)
    read(z.x[i]);
  for (int i = m - 5; i < m; i++)
    read(z.r[i]);
  in >> ws;
  need(in.eof() && !in.bad(), "trailing data");
  return z;
}
void coincide(const Arc &p, const Arc &q, int r) {
  for (int j = r; j < r + 2; j++)
    need(p.a[j] == q.a[j] && p.w[j] == q.w[j], "shared rectangle");
}
void compatibility(const Family &arcs) {
  for (int s : {0, 1})
    for (int a : {0, 1})
      for (int b : {0, 1}) {
        const auto &p = arcs[s][a][b].u;
        coincide(p, arcs[s][b][a].u, 0);
        coincide(p, arcs[a ? 0 : s][a][0].u, 2);
      }
}
void check_shape(const Arc &z) {
  auto c = [&](int j) { return I(z.a[j]) + I(-z.w[j], z.w[j]); };
  for (int j = 0; j < 4; j++) {
    double expected = j < 2 ? 0x1.b7cdfd9d7bdbbp-34 : 0x1.12e0be826d695p-29;
    need(z.w[j] == expected && z.w[j] <= 0x1p-28, "shape radii");
  }
  auto between = [](I a, int lo, int hi, int den) {
    need(a.valid() && a.l > rational(lo, den).r && a.r < rational(hi, den).l, "shape rectangle");
  };
  between(c(0), 198, 199, 1000);
  between(c(1), 138, 139, 1000);
  need(z.symbol ? c(0).r < rational(19811, 100000).l : c(0).l > rational(19813, 100000).r, "X symbol");
  between(c(2), 4, 6, 100000);
  between(c(3), 8650, 8652, 10000);
  // Test the section reconstruction independently at BOTH ends. All
  // admissible p are in the shooting box at a zero of the equations.
  int d = 8 * z.n;
  for (int j : {0, 1, 3, 4})
    need((I(z.x[d + j]) + I(-z.r[d + j], z.r[d + j])).mag() < rational(1, 10000).l, "section momentum");
  for (int k : {0, 2}) {
    int i = d + (k ? 3 : 0);
    D x = ball(z.a[k], z.w[k], -1), y = ball(z.a[k + 1], z.w[k + 1], -1);
    D p = ball(z.x[i], z.r[i], -1), q = ball(z.x[i + 1], z.r[i + 1], -1);
    I left = norm({x + .5, y}).t[0], right = norm({x - .5, y}).t[0];
    need(right.l > 0 && right.r < left.l && left.r < 1, "strict side order");
    if (k == 2) {
      need(sqt(right).l > rational(99, 100).r, "Y sides");
      I U = I(1) + recip(sqt(left)) + recip(sqt(right));
      need(U.r < (I(2) * sqt(I(8))).l, "large-root branch");
    }
    Cart t = launch(x, y, p, q);
    for (int j = 0; j < 3; j++) {
      need(sqt(norm(t.q[j] - t.q[ii(j)]).t[0]).l > rational(14, 10).r, "marker clearance");
      need(norm(t.p[j]).t[0].r < rational(1, 1000000).l, "marker speed");
    }
  }
}

string packet(int s, int turn, const string &labels) {
  need(turn == (s ? 1 : 4) && labels == (s ? "3231231" : "3232132"), "X labels");
  OutputChart c(turn);
  auto order = c.order();
  need(order == (s ? array<int, 3>{2, 3, 1} : array<int, 3>{1, 3, 2}) && c.sy == -1 &&
           c.sx == (s ? 1 : -1),
       "Y order");
  string tail;
  for (char digit : labels) {
    auto index = find(order.begin(), order.end(), digit - '0');
    need(index != order.end());
    tail += char('1' + (index - order.begin()));
  }
  need(tail == (s ? "2123123" : "2323123"), "Y labels");
  string block = string(tail.rbegin(), tail.rend()) + tail;
  need(block == (s ? "32132122123123" : "32132322323123"), "Y packet");
  for (int j = 0; j < 14; j++) {
    need((block[j] == '3' && block[(j + 1) % 14] == '3') == (j == 13), "packet boundary");
  }
  return block;
}
void clock_bounds(const Bound &b, int s) {
  need(0 < b.earliest && b.earliest <= b.latest, "clock order");
  need(b.earliest > rational(s ? 941735041 : 941733205, 100000000).r &&
           b.latest < rational(s ? 941735051 : 941733215, 100000000).l,
       "clock window");
  need(b.clear > rational(54822, 1000000000).r, "clearance");
}

// Signed slope matrices already include the signs (-,-,+,+).
struct Rows {
  double coupling = 0;
  array<double, 4> lo{}, hi{};
};
Rows curvature(const Port &p) {
  const Bound &b = p.b;
  const double *w = p.u.w;
  Rows rows;
  for (int j = 0; j < 4; j++) {
    need(b.slope[j][j].r < 31 && b.err[j] >= 0, "diagonal");
    I residual = b.err[j], total = b.err[j], cross = b.err[j];
    for (int k = 0; k < 4; k++) {
      I cost = I(b.slope[j][k].mag()) * I(w[k]);
      total = total + cost;
      if (k != j)
        residual = residual + cost;
      if (k / 2 != j / 2)
        cross = cross + cost;
      auto entry = [&](int row, int col) {
        return b.slope[row][col] + I(-b.err[row], b.err[row]) * recip(I(w[col]));
      };
      I x = entry(j, k), y = entry(k, j);
      need(x.valid() && y.valid() && x.l <= y.r && y.l <= x.r, "Hessian overlap");
    }
    I lower = b.slope[j][j] - residual * recip(I(w[j]));
    I upper = total * recip(I(w[j]));
    need(lower.valid() && upper.valid() && lower.l > rational(11365, 10000).r &&
             upper.r < rational(32115, 1000).l,
         "Gershgorin bounds");
    rows.lo[j] = lower.l;
    rows.hi[j] = upper.r;
    I diagonal = b.slope[j][j] * I(w[j]) - I(b.slope[j][j ^ 1].mag()) * I(w[j ^ 1]);
    need(diagonal.l > 0 && (I(23) * cross).r < diagonal.l, "opposite end coupling");
    rows.coupling = max(rows.coupling, (cross * recip(diagonal)).r);
  }
  need(rows.coupling < rational(42508952, 1000000000).l, "coupling ratio");
  return rows;
}
I face_value(const Port &p, int j, double side) {
  const auto &b = p.b;
  I value = b.center[j] + I(-b.err[j], b.err[j]);
  for (int k = 0; k < 4; k++) {
    double r = p.u.w[k];
    value = value + b.slope[j][k] * (k == j ? I(side * r) : I(-r, r));
  }
  need(value.valid());
  return value;
}
struct Faces {
  int signs = 0, rows = 0;
  double margin = 1, gap = 1, max_diagonal = 0;
  void test(const Port &p, int j, const Port *other = nullptr) {
    for (double side : {-1., 1.}) {
      I h = face_value(p, j, side);
      if (other)
        h = h + face_value(*other, j, side);
      if (side < 0)
        h = -h;
      need(h.valid() && h.l > 0x1p-29 && h.l > rational(211118, 100000000000000LL).r, "outward face");
      margin = min(margin, h.l);
      ++signs;
    }
    // Test row dominance directly. Do not infer it by subtracting two
    // already rounded face bounds.
    I diagonal, error;
    auto add = [&](const Port &q) {
      need(q.u.w[j] == p.u.w[j], "shared radius");
      diagonal = diagonal + q.b.slope[j][j];
      error = error + I(q.b.err[j]);
      for (int k = 0; k < 4; k++)
        if (k != j)
          error = error + I(q.b.slope[j][k].mag()) * I(q.u.w[k]);
    };
    add(p);
    if (other)
      add(*other);
    I g = diagonal * I(p.u.w[j]) - error;
    need(g.valid() && g.l > 0x1p-29 && g.l > rational(227, 100000000000LL).r &&
             diagonal.r < (other ? 62 : 31),
         "row dominance");
    gap = min(gap, g.l);
    max_diagonal = max(max_diagonal, diagonal.r);
    ++rows;
  }
};
Faces gluing(const Family &arcs) {
  Faces tests;
  int pairs = 0;
  for (int s : {0, 1})
    for (int a : {0, 1})
      for (int b : {0, 1}) {
        const auto &p = arcs[s][a][b];
        const auto &q = arcs[s][b][a];
        for (int j : {0, 1}) {
          tests.test(p, j, &q);
          if (!a)
            tests.test(p, j + 2);
          else
            for (int c : {0, 1})
              tests.test(p, j + 2, &arcs[1 - s][1][c]);
        }
        if (!b) {
          const auto &r = arcs[s][a][1];
          spectrum_check(p.u, p.b, r.u, r.b);
          ++pairs;
        }
      }
  need(tests.signs == 80 && tests.rows == 40 && pairs == 4, "family coverage");
  return tests;
}

#include "controls.hpp"
void run(const string &dir, const string &reference_path, bool controls) {
  Family arcs{};
  ifstream reference(reference_path);
  reference.imbue(locale::classic());
  for (int s : {0, 1})
    for (int a : {0, 1})
      for (int b : {0, 1}) {
        auto &u = arcs[s][a][b].u;
        u = parse(dir + "/arc" + to_string(s) + to_string(a) + to_string(b) + ".dat", reference, s, a,
                  b);
        check_shape(u);
      }
  reference >> ws;
  need(reference.eof() && !reference.bad(), "reference length");
  compatibility(arcs);
  int count = 0;
  for (int s : {0, 1})
    for (int a : {0, 1})
      for (int b : {0, 1}) {
        auto &p = arcs[s][a][b];
        Audit r = verify(p.u);
        p.b = r.out;
        auto rows = curvature(p);
        string block = packet(s, p.u.turn, r.monitor.labels);
        clock_bounds(p.b, s);
        check_exceptions();
        count += r.monitor.count;
        cout << "arc " << s << a << b << " tubes " << r.monitor.count << " turn " << p.u.turn << " X "
             << r.monitor.labels << " Y " << block.substr(7) << " packet " << block << "\n"
             << "  clock " << p.b.earliest << " " << p.b.latest << " clearance " << p.b.clear << "\n"
             << "  end-component upper " << r.monitor.slow << " interior-component lower "
             << r.monitor.fast << "\n"
             << "  inclusion " << r.max_ratio << " contraction " << r.contraction << " coupling "
             << rows.coupling << "\n"
             << "  dD upper " << r.deriv.event_upper << " XY " << r.deriv.forward << " YX "
             << r.deriv.backward << " infinity " << r.deriv.maxrow << " one " << r.deriv.maxcol << "\n";
        for (int j = 0; j < 4; j++)
          cout << "  row " << j << " " << rows.lo[j] << " " << rows.hi[j] << "\n";
        cout << flush;
      }
  need(count == 15616, "total tube count");
  auto faces = gluing(arcs);
  check_exceptions();
  cout << "sheets 8 tubes " << count << " rows " << faces.rows << " signs " << faces.signs
       << " spectrum pairs 4\n"
       << "face lower " << faces.margin << " dominance lower " << faces.gap << " diagonal upper "
       << faces.max_diagonal << "\n";
  if (controls)
    negative_controls(arcs);
}
} // namespace
int main(int argc, char **argv) {
  try {
    bool controls = argc == 4 && string(argv[3]) == "--controls";
    need(argc == 3 || controls, "expected a witness directory and reference numbers");
    check_mode();
    need(feclearexcept(FE_ALL_EXCEPT) == 0, "cannot clear arithmetic flags");
    cout << setprecision(17);
    run(argv[1], argv[2], controls);
    check_exceptions();
    cout << "validated\n" << flush;
    need(bool(cout), "output failure");
  } catch (const exception &ex) {
    cerr << "certificate rejected: " << ex.what() << "\n";
    return 2;
  }
}
