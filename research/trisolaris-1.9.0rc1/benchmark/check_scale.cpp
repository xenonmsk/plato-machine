// Compare the step product and reciprocal division with unbounded integer sums.
// Build at both fixed-point precisions. See docs/fast-confirmation.md.
#include "flow.cpp"
#include <random>

int main() {
  std::mt19937_64 rng(724396);
  int accepted = 0, refused = 0, compact = 0;
  for (int i = 0; i < 4800; ++i) {
    V<3> a;
    Z h;
    Z power = Z(1) << (P - 84);
    switch (i % 8) {
    case 0:
      h = power;
      break;
    case 1:
      h = power - 1;
      break;
    case 2:
      h = ((Z(1) << 100) - 1) * power;
      break;
    case 3:
      h = (Z(1) << 100) * power;
      break;
    case 4:
      h = unit - 1;
      break;
    case 5:
      h = unit + 1;
      break;
    case 6:
      h = unit;
      break;
    default:
      h = static_cast<unsigned long>(rng()) * power;
      break;
    }
    if (h % power == 0 && h / power < (Z(1) << 100))
      ++compact;
    const int divisor = 1 + i % (N + 1);
    bool exceeds = false;
    Z ref[3];
    for (int j = 0; j < 3; ++j) {
      Z x = 0;
      for (int n = 0; n < B / 64; ++n) {
        x <<= 64;
        x += static_cast<unsigned long>(rng());
      }
      x %= big(limit);
      if (i % 11 == 0)
        x = big(limit) - 1;
      if (i % 13 == 0)
        x = 1;
      if (i % 17 == 0)
        x = 0;
      if ((i + j) % 2)
        x = -x;
      a.x[j] = small(x);
      Z raw = (x * h) >> P;
      exceeds |= abs(raw) >= big(limit);
      ref[j] = (raw * (unit / divisor)) >> P;
    }
    try {
      auto actual = a.scale(small(h), divisor);
      if (exceeds)
        return 1;
      for (int j = 0; j < 3; ++j)
        if (big(actual.x[j]) != ref[j])
          return 1;
      ++accepted;
    } catch (const Stop &failure) {
      if (!exceeds || string(failure.reason) != "capacity")
        return 1;
      ++refused;
    }
  }
  printf("grid=%d compact=%d passed=%d expected_capacity=%d cases=%d\n", P,
         compact, accepted, refused, accepted + refused);
  return !refused || !compact || !accepted;
}
