// Approximate Newton data only. This executable produces no interval bounds.
// It drops radii after each step. Every accepted result is reintegrated by
// a separate kernel over a box centred on the polished nodes.
#include "taylor.hpp"

template <int M>
void approximate(B *par, B energy, int side, int order, double factor) {
  auto state = init<M>(par, energy, side);
  auto left = par[4 + side];
  int steps = 0;
  while (left.x > 0) {
    require(++steps < 20000);
    auto h = step_size(state, factor, left);
    state = series(state, h, order, false);
    for (auto &field : state) {
      field.x.r = 0;
      for (auto &g : field.g)
        g.r = 0;
    }
    left.x -= h.x;
  }
  auto values = chart(state);
  auto force = rhs(state);
  State<1> y;
  for (int j = 0; j < 8; ++j) {
    y[j].x = state[j].x;
    y[j].g[0] = force[j].x;
  }
  auto rate = chart(y);
  for (int j = 0; j < 5; ++j) {
    cout << big(values[j].x.x) << " ";
    for (auto &g : values[j].g)
      cout << big(g.x) << " ";
    cout << big(rate[j].g[0].x) << " ";
  }
  cout << endl;
}

int main() {
  try {
    int derivative, order, side;
    double factor;
    Z energy, x;
    cin >> derivative >> order >> factor >> energy >> side;
    require(cin.good() && order >= 2 && order <= 120 && factor > 0 &&
            factor < 1 && energy < 0 && (side == 0 || side == 1));
    B par[6];
    for (auto &p : par) {
      cin >> x;
      require(cin.good());
      p.x = smallZ(x);
    }
    require(par[4].x > 0 && par[5].x > 0);
    B E;
    E.x = smallZ(energy);
    if (derivative)
      approximate<4>(par, E, side, order, factor);
    else
      approximate<0>(par, E, side, order, factor);
    return 0;
  } catch (const exception &e) {
    cerr << e.what() << endl;
    return 2;
  }
}
