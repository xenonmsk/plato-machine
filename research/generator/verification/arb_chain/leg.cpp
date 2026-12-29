// One leg of an asymmetric chain. Only the proof and arb commands emit
// enclosures.
#include "../arb_euler/flow.hpp"
#include "series.hpp"
#include <memory>
namespace {
B read_scalar() {
  std::string s;
  std::cin >> s;
  const auto p = s.find(':');
  test(!s.empty() && p != std::string::npos && p < 360, "invalid dyadic");
  int e = std::stoi(s.substr(p + 1));
  test(e >= -2048 && e <= 1024, "exponent");
  B a;
  fmpz_t n;
  fmpz_init(n);
  int rc = fmpz_set_str(n, s.substr(0, p).c_str(), 10);
  arb_set_fmpz(a.a, n);
  fmpz_clear(n);
  test(rc == 0, "integer");
  arb_mul_2exp_si(a.a, a.a, e);
  return a;
}
void show(const B &a) {
  test(arb_is_finite(a.a), "nonfinite result");
  std::cout << a.dump() << "\n";
}

} // namespace
int main() {
  try {
    std::string mode;
    int end;
    std::cin >> mode >> bits >> degree >> variational >> fraction >> end;
    test(bits >= 80 && bits <= 640 && degree >= 12 && degree <= 150 &&
             variational >= 8 && variational <= degree && fraction >= .005 &&
             fraction <= .22,
         "invalid settings");
    State initial, radii;
    for (auto &x : initial)
      x = read_scalar();
    B time = read_scalar();
    test(time.positive(), "duration");
    if (mode == "shoot" || mode == "linear") {
      auto f = fast::integrate(initial, radii, time, B(0), end, false,
                               mode == "linear");
      std::cout << "estimate " << f.steps << "\n";
      for (auto &x : f.point)
        show(x);
      if (mode == "linear") {
        for (auto &row : f.jac)
          for (auto &x : row)
            show(x);
        for (auto &x : f.rhs)
          show(x);
      }
    } else {
      test((mode == "proof" || mode == "arb") && (end == 0 || end == 1),
           "command");
      for (auto &x : radii)
        x = read_scalar();
      auto dt = read_scalar();
      auto f = mode == "arb"
                   ? validated_flight(initial, radii, time, dt, end)
                   : fast::integrate(initial, radii, time, dt, end, true, true);
      std::cout << "proof " << f.steps << "\n";
      for (auto &b : f.point)
        show(b);
      for (auto &b : f.box)
        show(b);
      for (auto &row : f.jac)
        for (auto &b : row)
          show(b);
      for (auto &b : f.rhs)
        show(b);
      show(f.distance);
    }
  } catch (const std::exception &e) {
    std::cerr << "inconclusive: " << e.what() << "\n";
    return 2;
  }
}
