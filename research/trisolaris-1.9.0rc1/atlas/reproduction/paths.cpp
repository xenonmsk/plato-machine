// Offline half-period samples. Reuse the numerical checker and retain
// the launch plus the successive accepted endpoints of each short flight.
#include "midpoint.cpp"
#include <utility>
#include <vector>

// output and word follow the same convention as propagate() in midpoint.cpp.
// Each sample contains the Cartesian coordinates of all three bodies.
extern "C" int sample_leg(const double *data, double factor, double tolerance,
                          double *output, char *word, double *samples, int capacity) {
  if (capacity < 1 || !(factor > 0 && tolerance > 0)) return 5;
  S y{};
  for (int i = 0; i < 12; ++i)
    y[i] = Pair(data[2 * i], data[2 * i + 1]);
  Pair remain(data[24], data[25]), energy(data[26], data[27]);
  Monitor monitor;
  int middle = 0;
  double tau = scale(y, monitor, energy, middle), sign = 0;
  auto capture = [&]() {
    for (int j = 0; j < 6; ++j)
      *samples++ = y[j].a;
  };
  capture();
  while (remain.a > 0) {
    if (monitor.steps >= 24000 || monitor.steps + 1 >= capacity || !(tau > 0))
      return 1;
    Pair h = std::min(remain.a, tau * factor);
    if (h.a == remain.a) h = remain;
    int retries = 0;
    while (!step(y, h, monitor, tolerance)) {
      h = h * .5;
      if (++retries > 8) return 2;
    }
    ++monitor.steps;
    remain = remain - h;
    tau = scale(y, monitor, energy, middle);
    double now = area(y).a;
    if (sign * now < 0) {
      if (monitor.crossings >= 250) return 3;
      word[monitor.crossings++] = char('0' + middle);
    }
    sign = now;
    capture();
  }
  if (!(tau > 0)) return 4;
  for (int i = 0; i < 12; ++i)
    output[i] = y[i].a;
  output[12] = monitor.clearance;
  output[13] = monitor.energy;
  output[14] = monitor.spin;
  output[15] = monitor.drift;
  output[16] = monitor.steps;
  output[17] = monitor.cost;
  return 0;
}

// Douglas–Peucker simplification of a single body on a single flight.
// Measure distance to the finite chord, including both endpoints.
extern "C" int simplify(const double *points, int n, double threshold,
                        unsigned char *keep) {
  if (n < 2 || n > 24001 || !(threshold > 0)) return 1;
  std::fill_n(keep, n, 0);
  keep[0] = keep[n - 1] = 1;
  std::vector<std::pair<int, int>> work{{0, n - 1}};
  while (!work.empty()) {
    auto [first, last] = work.back();
    work.pop_back();
    const auto x = points[2 * first], y = points[2 * first + 1];
    const auto u = points[2 * last] - x, v = points[2 * last + 1] - y;
    const double norm = u * u + v * v;
    int pivot = -1;
    double limit = threshold * threshold;
    for (int j = first + 1; j < last; ++j) {
      const auto a = points[2 * j] - x, b = points[2 * j + 1] - y;
      const double t = norm == 0 ? 0 : std::clamp((u * a + v * b) / norm, 0., 1.);
      const double du = a - t * u, dv = b - t * v;
      const double distance = du * du + dv * dv;
      if (distance > limit) {
        limit = distance;
        pivot = j;
      }
    }
    if (pivot > 0) {
      keep[pivot] = 1;
      work.emplace_back(first, pivot);
      work.emplace_back(pivot, last);
    }
  }
  return 0;
}
