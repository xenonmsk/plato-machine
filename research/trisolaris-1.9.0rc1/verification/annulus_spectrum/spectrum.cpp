// Tangent transport in the three-dimensional Jacobi problem.
// The input fixed shooting enclosure keeps epsilon and the end time
// constant with respect to all state variations.
#include "../annuli/jacobi.hpp"
namespace {
using Engine = JetEngine<false>;
using V = array<array<B, 4>, 4>;
using TimeSeries = array<V, N + 1>;

// F_z(x,y,z) has normal derivative (x*x+y*y)^(-3/2) at z=0.
// Position order is X_z, Y_z, followed by their velocities.
void vertical(Engine &flow, TimeSeries &Z, V initial, B step, int degree) {
  Z[0] = initial;
  B e = flow.e.a, a = sq(e) / 2, b = -sq(e) * e * 3 / 4;
  for (int k = 0; k < degree; k++) {
    for (int c = 0; c < 4; c++) {
      B inner, minus, plus;
      for (int j = 0; j <= k; j++) {
        B x = Z[k - j][0][c], y = Z[k - j][1][c];
        inner = inner + x * flow.pairs[0].w[j].a;
        minus = minus + (y - e * x / 2) * flow.pairs[1].w[j].a;
        plus = plus + (y + e * x / 2) * flow.pairs[2].w[j].a;
      }
      Z[k + 1][0][c] = Z[k][2][c] * step / (k + 1);
      Z[k + 1][1][c] = Z[k][3][c] * step / (k + 1);
      Z[k + 1][2][c] = (a * (minus - plus) - inner) * step / (k + 1);
      Z[k + 1][3][c] = b * (minus + plus) * step / (k + 1);
    }
  }
}

V normal_tube(Engine &flow, V initial, B step) {
  V box = initial;
  TimeSeries tmp;
  B span = (step / 2).extra(step / 2);
  for (int pass = 0; pass < 24; pass++) {
    vertical(flow, tmp, box, 1, 1);
    bool full = true;
    for (int i = 0; i < 4; i++)
      for (int j = 0; j < 4; j++) {
        B guess = initial[i][j] + span * tmp[1][i][j];
        auto &x = box[i][j];
        if (!guess.inside(x)) {
          full = false;
          arb_union(x.a, guess.a, initial[i][j].a, bits);
          x = x.extra(guess.rad() / 4 + B::pow2(12 - bits));
        }
      }
    if (full)
      return box;
  }
  throw runtime_error("unresolved normal tube");
}

void solve(Four c, int steps) {
  auto [v, w, e, h] = c;
  test(e.positive() && h.positive() && steps >= 40 && steps <= 200, "profile");
  B dt = h / steps;
  V Z;
  for (int i = 0; i < 4; i++)
    Z[i][i] = 1;
  for (int col = 0; col < 8; col += 3) {
    Vec z{1, 0, 1, 0, 0, D(v), 0, D(w)};
    for (int j = 0; j < 3 && col + j < 8; j++)
      z[col + j].g[j] = 1;
    Engine flow(e);
    flow.e = D(e);
    for (int k = 0; k < steps; k++) {
      auto domain = flow.tube(z, dt);
      flow.eval(domain, dt, N, false);
      Vec remainder;
      for (int i = 0; i < 8; i++)
        remainder[i] = flow.u[i][N];
      V tail;
      TimeSeries series;
      if (col == 0) {
        auto box = normal_tube(flow, Z, dt);
        vertical(flow, series, box, dt, N);
        tail = series[N];
      }
      flow.eval(z, dt, N - 1, false);
      for (int i = 0; i < 8; i++) {
        D sum;
        for (int j = 0; j < N; j++)
          sum = sum + flow.u[i][j];
        for (int j = 0; j < 4; j++)
          sum.at(j) = sum.at(j).extra(remainder[i].at(j).upperabs());
        z[i] = sum;
      }
      if (col == 0) {
        vertical(flow, series, Z, dt, N - 1);
        for (int i = 0; i < 4; i++)
          for (int j = 0; j < 4; j++) {
            B sum;
            for (int l = 0; l < N; l++)
              sum = sum + series[l][i][j];
            Z[i][j] = sum.extra(tail[i][j].upperabs());
          }
      }
    }
    for (int i = 0; i < 8; i++) {
      if (col == 0)
        emit("f" + to_string(i), z[i].a);
      for (int j = 0; j < 3 && col + j < 8; j++)
        emit("J" + to_string(i) + to_string(col + j), z[i].g[j]);
    }
  }
  for (int i = 0; i < 4; i++)
    for (int j = 0; j < 4; j++)
      emit("Z" + to_string(i) + to_string(j), Z[i][j]);
  cout << "complete\n";
}
} // namespace
int main() {
  try {
    bits = 224;
    int steps, radius;
    test(bool(cin >> steps >> radius) && radius >= 48 && radius < 148,
         "bad profile");
    Four c;
    cout << "jacobi-tangent 1 " << steps << " " << radius << " " << N << " "
         << bits << "\n";
    for (int j = 0; j < 4; j++) {
      string line;
      test(bool(getline(cin >> ws, line)) && line.size() < 150,
           "invalid center");
      test(arb_load_str(c[j].a, line.c_str()) == 0 && arb_is_finite(c[j].a) &&
               arb_is_exact(c[j].a),
           "bad point");
      emit("z" + to_string(j), c[j]);
      c[j] = c[j].extra(B::pow2(-radius));
    }
    solve(c, steps);
    return 0;
  } catch (const exception &e) {
    cerr << e.what() << "\n";
    return 2;
  }
}
