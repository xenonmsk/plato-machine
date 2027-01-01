#include "fixed.hpp"
int main() {
  try {
    int sign = 0;
    std::cin >> sign;
    check(sign == 1 || sign == -1, "sign");
    B tangent = read();
    array<B, 4> center;
    for (auto &z : center)
      z = read();
    std::string extra;
    check(!(std::cin >> extra), "unconsumed input");
    std::cout << "edge 1 " << precision << " " << steps << " 32 18 113\n";
    Flow<1, 32> point;
    point.run(center, tangent, sign);
    I radius = S >> 113;
    for (auto &x : center)
      x = x + B(-radius, radius);
    Flow<4, 18> diff;
    diff.run(center, tangent, sign);
    std::cout << "ok\n";
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
}
