// q3=-q1-q2. Area A=det(q1,q2) vanishes exactly at collinearity.
// Every step begins/ends with known sign, except the initial Euler node.
template <int M> B area2(const State<M> &s) { return s[0].x * s[3].x - s[2].x * s[1].x; }
template <int M> B area_speed(const State<M> &s) {
  return s[4].x * s[3].x - s[6].x * s[1].x + s[0].x * s[7].x - s[2].x * s[5].x;
}
int orientation(B a) { return a.low() > 0 ? (a.x > 0 ? 1 : -1) : 0; }
template <int M> int middle(const State<M> &s) {
  B q[3][2];
  for (int i = 0; i < 2; i++) {
    q[0][i] = s[i].x;
    q[1][i] = s[i + 2].x;
    q[2][i] = -q[0][i] - q[1][i];
  }
  for (int a = 0; a < 3; a++) {
    B dot;
    for (int i = 0; i < 2; i++)
      dot = dot + (q[(a + 1) % 3][i] - q[a][i]) * (q[(a + 2) % 3][i] - q[a][i]);
    if (orientation(dot) < 0)
      return a + 1;
  }
  throw runtime_error("ambiguous middle");
}
