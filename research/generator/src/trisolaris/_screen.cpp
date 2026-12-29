// Low-cost numerical scout. Never used to validate or accept a solution.
#define SAMPLES_ONLY
#include "_flight.cpp"

namespace {
double speed_square(const State &s) {
  double k = 0;
  for (int i = 4; i < 8; i++)
    k += (2 * s[i].value + s[i ^ 2].value) * s[i].value;
  return k;
}
} // namespace

// Return one row per transverse maximum, keeping only the time and speed.
// The analytical Taylor coefficients already stored for this step give
// dense values without re-integrating the orbit during root isolation.
extern "C" int screen(double vx, double vy, double horizon, int count,
                      double *out) {
  State s = {-1, 0, 1, 0, vx, vy, vx, vy};
  TaylorStep step;
  double t = 0;
  for (int j = 0; j < 6000; j++) {
    if (t >= horizon)
      return j;
    double h = std::min(horizon - t, step.build(s));
    if (!(h > 1e-12))
      return -1;
    auto next = step.evaluate(h);
    if (!(std::isfinite(dilation(next).value)))
      return -2;
    for (int k = 0; k < 3; k++)
      if (distance2(next, k) < 1e-18)
        return -3;
    if (dilation(s).value > 0 && dilation(next).value <= 0) {
      double lo = 0, hi = h;
      for (int it = 0; it < 42; it++) {
        double u = (lo + hi) * .5;
        if (dilation(step.evaluate(u)).value > 0)
          lo = u;
        else
          hi = u;
      }
      double event = (lo + hi) * .5;
      *out++ = t + event;
      *out++ = std::sqrt(speed_square(step.evaluate(event)));
      if (--count == 0)
        return j + 1;
    }
    s = next;
    t += h;
  }
  return -4;
}
