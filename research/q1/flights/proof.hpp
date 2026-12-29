#include "validate.hpp"
#include <vector>
#include <string>
#include <fstream>
#include <locale>
#include <iomanip>
using namespace std;
namespace {
using Pairs = vector<pair<int, I>>;
struct Bound {
  I center[4];
  I slope[4][4];
  double err[4];
  double clear, earliest, latest;
};
struct Arc {
  int n, symbol, same, other, turn, split, order;
  vector<double> x, r, cfg;
  double a[4], w[4];
};
// J is sparse by columns. The dense inverse estimate is stored by rows.
vector<double> inverse(const vector<Pairs> &J) {
  // No accuracy assumptions on this numerical preconditioner.
  int m = J.size();
  vector<double> a(m * m, 0), b(m * m, 0);
  for (int i = 0; i < m; i++) {
    for (auto [j, v] : J[i])
      a[j * m + i] = v.v();
    b[i * m + i] = 1;
  }
  for (int i = 0; i < m; i++) {
    int j = i;
    for (int k = i + 1; k < m; k++)
      if (abs(a[k * m + i]) > abs(a[j * m + i]))
        j = k;
    if (i != j)
      for (int k = 0; k < m; k++) {
        swap(a[i * m + k], a[j * m + k]);
        swap(b[i * m + k], b[j * m + k]);
      }
    need(a[i * m + i] != 0);
    double u = 1 / a[i * m + i];
    for (int k = i; k < m; k++)
      a[i * m + k] *= u;
    for (int k = 0; k < m; k++)
      b[i * m + k] *= u;
    for (int l = 0; l < m; l++) {
      if (l == i || a[l * m + i] == 0)
        continue;
      double t = a[l * m + i];
      for (int k = i; k < m; k++)
        a[l * m + k] -= t * a[i * m + k];
      for (int k = 0; k < m; k++)
        b[l * m + k] -= t * b[i * m + k];
    }
  }
  return b;
}
I readI(const double *p) {
  I a = {*p, *(p + 1)};
  need(a.valid());
  return a;
}
struct Derivatives {
  double forward, backward, maxrow, maxcol, event_upper;
  array<array<I, 4>, 4> matrix;
};
void check_crossing(I rate) {
  need(rate.valid() && rate.r < rational(-29, 10).l, "event transversality");
}
Derivatives passage(int n, const vector<double> &data, const vector<double> &extra) {
  using Matrix = std::array<std::array<I, 8>, 8>;
  auto multiply = [&](const Matrix &U, const Matrix &V) {
    Matrix C{};
    for (int i = 0; i < 8; i++)
      for (int j = 0; j < 8; j++) {
        for (int k = 0; k < 8; k++)
          C[i][j] = C[i][j] + U[i][k] * V[k][j];
        need(C[i][j].valid());
      }
    return C;
  };
  std::vector<Matrix> J(n + 1);
  for (int k = 0; k < n; k++)
    for (int i = 0; i < 8; i++)
      for (int j = 0; j < (k ? 8 : 4); j++)
        J[k][i][j] = readI(&data[20 * (8 * k + i) + 2 + 2 * j]);
  // Restrict the fixed-duration transfer to the moving D=0 section.
  // h is E times the endpoint field. The D row has zero-based index 2.
  I h[5], E[5][8];
  for (int i = 0; i < 5; i++)
    for (int l = 0; l < 8; l++) {
      E[i][l] = readI(&extra[20 * i + 2 + 2 * l]);
      h[i] = h[i] + E[i][l] * readI(&extra[100 + 20 * l]);
    }
  check_crossing(h[2]);
  for (int i = 0; i < 4; i++)
    for (int l = 0; l < 8; l++) {
      int j = i + (i >= 2);
      J[n][i][l] = E[j][l] - h[j] * E[2][l] * recip(h[2]);
      need(J[n][i][l].valid());
    }
  // The balanced product encloses exactly the same derivative as a
  // left-associated product, with less interval overestimation.
  auto chain = [&](auto &self, int l, int r) -> Matrix {
    if (r == l + 1)
      return J[l];
    int mid = l + (r - l) / 2;
    return multiply(self(self, mid, r), self(self, l, mid));
  };
  Matrix jac = chain(chain, 0, n + 1);
  I row[4], col[4];
  for (int i = 0; i < 4; i++)
    for (int j = 0; j < 4; j++) {
      I a = jac[i][j];
      need(a.valid());
      row[i] = row[i] + I(a.mag());
      col[j] = col[j] + I(a.mag());
    }
  // X and Y coordinates are (x,y,p_x,p_y), with p=L times the
  // velocity of vertex three in the base-edge frame.
  const int wx[] = {34, 7, 1000, 257}, wy[] = {876, 47, 1000, 53};
  // For a symplectic 4x4 matrix J, the inverse entries in absolute
  // value are |J[j xor 2][i xor 2]|. Time reversal changes only signs.
  double xnorm = 0, ynorm = 0;
  for (int i = 0; i < 4; ++i) {
    I forward, backward;
    for (int j = 0; j < 4; ++j) {
      forward = forward + I(jac[i][j].mag()) * I(wx[j]);
      backward = backward + I(jac[j ^ 2][i ^ 2].mag()) * I(wy[j]);
    }
    forward = forward * recip(I(wy[i]));
    backward = backward * recip(I(wx[i]));
    need(forward.valid() && forward.r < 1432674);
    need(backward.valid() && backward.r < 36082231);
    xnorm = max(xnorm, forward.r);
    ynorm = max(ynorm, backward.r);
  }
  double maxrow = 0, maxcol = 0;
  for (int i = 0; i < 4; i++) {
    need(row[i].valid() && col[i].valid());
    maxrow = std::max(maxrow, row[i].r);
    maxcol = std::max(maxcol, col[i].r);
  }

  need(maxrow < 0x1p27 && maxcol < 0x1p28, "unweighted map derivative");
  Derivatives result{xnorm, ynorm, maxrow, maxcol, h[2].r, {}};
  for (int i = 0; i < 4; i++)
    for (int j = 0; j < 4; j++)
      result.matrix[i][j] = jac[i][j];
  return result;
}

struct Audit {
  double contraction, max_ratio;
  Bound out;
  Derivatives deriv;
  Monitor monitor;
};
Audit verify(const Arc &z) {
  int n = z.n, d = n * 8, m = d + 5;
  int id = z.turn;
  need(2 <= n && n <= 250 && id >= 0 && id < 12);
  need(int(z.cfg.size()) == 10 * n && int(z.x.size()) == m && int(z.r.size()) == m);
  for (int i = 0; i < n; i++) {
    double p = z.cfg[i * 10];
    need(p == 0 || p == 1 || p == 2, "chart index");
    double duration = z.cfg[10 * i + 1];
    need(isfinite(duration) && (i + 1 < n ? duration > 0 : duration == 0), "reference duration");
  }
  for (int i = 0; i < m; i++)
    need(z.r[i] > 0 && z.r[i] < 10 && isfinite(z.x[i]));
  for (int k = 0; k < 4; k++)
    need(isfinite(z.a[k]) && z.w[k] > 0 && z.w[k] < .01);
  vector<double> q(d * 20), v(263);
  Audit result{};
  Track track;
  calc(z.a, z.w, z.cfg.data(), n, z.x.data(), z.r.data(), id, q.data(), v.data(), z.split, z.order,
       track, result.monitor);
  // Re-use the newly enclosed jets of this very shot.
  result.deriv = passage(n, q, v);
  // F = current node minus propagated input, followed by five
  // terminal rows: two prescribed shapes, D, two prescribed momenta.
  // Slot offsets 18/19 are centre values, 2..17 are variations.
  vector<I> res(m);
  vector<Pairs> J(m), K(4);
  for (int i = 0; i < d; i++) {
    auto y = &q[20 * i];
    res[i] = I(z.x[i]) - readI(y + 18);
    J[i].emplace_back(i, I(1));
    if (i < 8) {
      for (int k = 0; k < 2; k++) {
        K[k].emplace_back(i, -readI(y + 2 + 2 * k));
        J[d + k].emplace_back(i, -readI(y + 6 + 2 * k));
      }
    } else {
      for (int k = 0; k < 8; k++)
        J[8 * (i / 8 - 1) + k].emplace_back(i, -readI(y + 2 + 2 * k));
    }
    if (i >= d - 8)
      J[d + 2].emplace_back(i, -readI(&v[100 + 20 * (i - (d - 8))]));
  }
  for (int j = 0; j < 5; j++) {
    auto p = &v[20 * j];
    res[d + j] = readI(p + 18);
    for (int i = 0; i < 8; i++)
      J[d - 8 + i].emplace_back(d + j, readI(p + 2 + 2 * i));
    if (j < 2) {
      res[d + j] = res[d + j] - I(z.a[j + 2]);
      K[2 + j].emplace_back(d + j, -I(1));
    }
    if (j >= 3) {
      res[d + j] = res[d + j] - I(z.x[d + j]);
      J[d + j].emplace_back(d + j, I(-1));
    }
  }
  auto B = inverse(J);
  result.out.clear = v[260];
  result.out.earliest = v[261];
  result.out.latest = v[262];
  for (int i = 0; i < m; i++) {
    auto b = &B[m * i];
    I defect, tangent, cross;
    for (int j = 0; j < m; j++) {
      need(isfinite(b[j]));
      defect = defect - I(b[j]) * res[j];
      I a = (i == j) ? 1 : 0;
      for (auto [k, c] : J[j])
        a = a - I(b[k]) * c;
      need(a.valid());
      tangent = tangent + I(a.mag()) * I(z.r[j]);
    }
    I lin[4];
    for (int j = 0; j < 4; j++) {
      I a;
      for (auto [k, c] : K[j])
        a = a - I(b[k]) * c;
      need(a.valid());
      lin[j] = a;
      cross = cross + I(a.mag()) * I(z.w[j]);
    }
    need(defect.valid() && tangent.valid() && cross.valid());
    I total = I(defect.mag()) + tangent + cross;
    need(total.valid());
    // A row of |B F0| + |Id - B Fz| r + |B Fa| w < r.
    need(total.r < z.r[i], "shooting inclusion");
    result.max_ratio = max(result.max_ratio, UP(total.r / z.r[i]));
    result.contraction = max(result.contraction, UP(tangent.r / z.r[i]));
    if (i >= d && i != d + 2) {
      int l = (i < d + 2) ? i - d : i - d - 1;
      I sign = (i < d + 2) ? -1 : 1;
      result.out.center[l] = sign * (I(z.x[i]) + defect);
      result.out.err[l] = tangent.r;
      for (int j = 0; j < 4; j++)
        result.out.slope[l][j] = sign * lin[j];
    }
  }
  need(result.max_ratio < rational(844, 1000).l && result.contraction < rational(58, 1000).l,
       "normalized shooting bounds");
  return result;
}
} // namespace
