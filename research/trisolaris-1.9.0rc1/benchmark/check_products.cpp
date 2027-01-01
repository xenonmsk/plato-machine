// Compare guarded products with arbitrary-size integer sums.
#include "flow.cpp"
#include <random>
std::mt19937_64 rand64(246810);
constexpr int width = P == 128 ? 157 : 288;
static int ok = 0, slow = 0, capacity = 0;
X sample(int bits, int id) {
  X n = 1;
  if (id == 0)
    return 0;
  if (id == 1)
    return 1;
  if (id == 2)
    return -1;
  if (id == 3)
    return (n << bits) - 1;
  if (id == 4)
    return 1 - (n << bits);
  if (id == 5)
    return (n << (bits - 1));
  if (id == 6)
    return -(n << (bits - 1));
  if (id == 7)
    return (n << (bits - 1)) - 1;
  if (id == 8)
    return 1 - (n << (bits - 1));
  Z q = 0;
  for (int j = 0; j < 5; j++) {
    q <<= 64;
    q += static_cast<unsigned long>(rand64());
  }
  q &= (Z(1) << bits) - 1;
  return small((id & 1) ? -q : q);
}
template <int D, int C, int L> void test_one(int k, int pass) {
  V<D> a, b, row;
  HighProduct<D, C, L> part;
  Z sum[D]{};
  SplitCoefficient<D> sa, sb;
  for (int j = 0; j <= k; j++) {
    for (int t = 0; t < D; t++) {
      int s = pass < 10 ? pass : rand64() % 24;
      int r = pass < 10 ? pass : rand64() % 24;
      a.x[t] = sample(width - 3 * j, s);
      b.x[t] = sample(width - 3 * (k - j), r);
    }
    if (!sa.load(a, j) || !sb.load(b, k - j))
      throw Stop{"Unexpected input range"};
    int m = pass % 3 == 0 ? 1 : (pass % 3 == 1 ? 2 : -2 * k - j);
    part.add(sa, sb, m);
    sum[0] += big(a.x[0]) * big(b.x[0]) * m;
    for (int c = 1; c < D; c++)
      sum[c] += (big(a.x[c]) * big(b.x[0]) + big(a.x[0]) * big(b.x[c])) * m;
  }
  bool use;
  try {
    use = part.value(row, k);
  } catch (Stop e) {
    for (int c = 0; c < D; c++)
      if (abs(Z(sum[c] >> P)) >= big(limit)) {
        ++capacity;
        return;
      }
    throw e;
  }
  if (use) {
    ++ok;
    for (int i = 0; i < D; i++)
      if (big(row.x[i]) != (sum[i] >> P))
        throw Stop{"mismatch"};
  } else
    ++slow;
}
template <int D> void tests(int n) {
  for (int k = 0; k < N; k++)
    for (int p = 0; p < n; p++) {
      V<D> boundary;
      SplitCoefficient<D> split;
      boundary.x[0] = X(1) << (width - 3 * k);
      if (split.load(boundary, k))
        throw Stop{"range not enforced"};
      if constexpr (P == 128) {
        switch ((128 + 3 * k - 35) / 53 - 1) {
        case 0:
          test_one<D, 0, 3>(k, p);
          break;
        case 1:
          test_one<D, 1, 3>(k, p);
          break;
        case 2:
          test_one<D, 2, 3>(k, p);
          break;
        case 3:
          test_one<D, 3, 3>(k, p);
          break;
        }
      } else if (k >= 28) {
        switch ((P + 3 * k - 30 - 88) / 55) {
        case 4:
          test_one<D, 4, 5>(k, p);
          break;
        case 5:
          test_one<D, 5, 5>(k, p);
          break;
        case 6:
          test_one<D, 6, 5>(k, p);
          break;
        case 7:
          test_one<D, 7, 5>(k, p);
          break;
        }
      } else {
        switch ((P + 3 * k - 88) / 55) {
        case 3:
          test_one<D, 3, 6>(k, p);
          break;
        case 4:
          test_one<D, 4, 6>(k, p);
          break;
        }
      }
    }
}
int main() {
  try {
    tests<1>(120);
    tests<3>(120);
    if (!slow || !ok || ok + slow + capacity != N * 240)
      throw Stop{"uncovered degree"};
    printf("grid=%d fast=%d fallback=%d capacity=%d total=%d\n", P, ok, slow,
           capacity, ok + slow + capacity);
  } catch (Stop s) {
    printf("FAIL %s\n", s.reason);
    return 1;
  }
}
