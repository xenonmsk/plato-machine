// Arithmetic cross-check only. No differential equation is evaluated.
#include "fixed.hpp"

int main() {
  try {
    int count = 0;
    std::cin >> count;
    check(count > 0 && count <= 4096, "probe count");
    for (int j = 0; j < count; j++) {
      B x = read(), y = read();
      write(x * y);
      write(x / 31);
      if (y.l > 0) {
        write(y.inv());
        write(y.root());
      }
    }
  } catch (const std::exception &e) {
    std::cerr << e.what() << "\n";
    return 1;
  }
}
