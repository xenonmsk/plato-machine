// Local parameter persistence at fixed energy, using only the verified base
// return.
#define main archived_main
#include "arc.cpp"
#undef main
#include "kernel.inc"
namespace {
using Mat4 = array<Row4, 4>;
Row4 product(const Row4 &v, const Mat4 &m) {
  Row4 w{};
  for (int j = 0; j < 4; j++)
    for (int i = 0; i < 4; i++)
      w[j] = w[j] + v[i] * m[i][j];
  return w;
}
B determinant(const Mat4 &m) {
  Matrix mat(4);
  for (int i = 0; i < 4; i++)
    for (int j = 0; j < 4; j++)
      mat.set(i, j, m[i][j]);
  B det;
  arb_mat_det(det.a, mat.m, bits);
  return det;
}
Mat4 reduced(const Trajectory &tr, const Start &origin) {
  State at = tr.range(), box;
  B rad = B::pow2(-34);
  auto geom = tube(box, at, B(0).extra(rad));
  B z = rad * maximum(B(1), norm(geom.g));
  test(z < B(1) / 2 && sign(rate(box)) != 0, "time");
  test((-alpha(at)/rate(box)).upperabs()<rad,"event bracket");
  test(sign(rate(box))<0 && middle(box)==2,"exchange orientation");
  cout<<"time displacement "<<(-alpha(at)/rate(box)).upperabs().show(16)<<endl;
  auto X = origin;
  for (int i = 0; i < 8; i++)
    X[i].val = box[i];
  for (int k = 0; k < 4; k++) {
    State column{};
    B size;
    for (int i = 0; i < 8; i++) {
      for (int j = 0; j < 8; j++)
        column[i] = column[i] + tr.accumulated.get(i, j) * origin[j].diff[k];
      size = maximum(size, column[i].upperabs());
    }
    for (B &x : column)
      x = x.extra(2 * z * size);
    B dA = column[0] * box[3] + box[0] * column[3] - column[1] * box[2] -
           box[1] * column[2];
    for (int j = 0; j < 8; j++)
      X[j].diff[k] = column[j] - geom.f[j] * dA / rate(box);
  }
  // Exchange labels 1 and 3. The four outputs are invariant under proper
  // rotation.
  for (int k : {0, 1, 4, 5}) {
    X[k + 2] = X[k + 2] - X[k];
    X[k] = 0 - X[k];
  }
  auto D2 = X[0] * X[0] + X[1] * X[1];
  auto l = 1 - (X[0] * X[2] + X[1] * X[3]) / D2;
  D4 I = 0, radial = 0, u = 0;
  for (int j = 0; j < 3; j++) {
    auto a = j < 2 ? X[2 * j] : X[0] - X[2];
    auto b = j < 2 ? X[2 * j + 1] : X[1] - X[3];
    auto p = j < 2 ? X[2 * j + 4] : X[4] - X[6];
    auto q = j < 2 ? X[2 * j + 5] : X[5] - X[7];
    I = I + (a * a + b * b) / 3;
    radial = radial + (a * p + b * q) / 3;
    u = u + 1 / radical(a * a + b * b);
  }
  auto beta = (((1 - l) * X[4] - X[6]) * (0 - X[0]) +
               ((1 - l) * X[5] - X[7]) * (0 - X[1])) /
              radical(3 * I);
  auto a = radial / radical(I);
  test(l.val.positive() && l.val<B(1)/2 && B(1)<u.val,"chart domain");
  return {l.diff, u.diff, a.diff, beta.diff};
}
void certificate() {
  auto origin = section(B::pow2(-50), false);
  auto tr = start(origin);
  B time, tau = B::parse(peak), H = B::parse(half_cycle);
  advance_to(tr, time, tau);
  auto g = sensitivity(tr, origin);
  advance_to(tr, time, H);
  auto M = reduced(tr, origin);
  for (const auto &r : M) {
    cout << "matrix";
    for (auto v : r)
      cout << " " << v.show(15);
    cout << endl;
  }
  B normM,normErr;
  B s=B(269)/50,Q=B(227)/10;
  for(int i=0;i<4;i++){
    B mag,err;
    auto r=product(M[i],M);
    for(int j=0;j<4;j++){
      int factor=((i<2)==(j<2)?1:-1);
      B w=r[j]-s*M[i][j];
      B v=w+factor*w+Q*B(i==j?1:0);
      mag=mag+M[i][j].upperabs();
      err=err+v.upperabs();
      cout<<"entry "<<i<<" "<<j<<" "<<M[i][j].dump()<<endl;
    }
    normM=maximum(normM,mag);
    normErr=maximum(normErr,err);
  }
  cout<<"norm "<<normM.show(14)<<" error "<<normErr.show(14)<<endl;
  test(normM<B(32),"entry");
  test(normErr<B(1),"criterion");
  test(B(5)*(2+2*s+normErr)<B(4)*Q,"growth");
  test(B(32)*B::pow2(-50)+B::pow2(-76)<B::pow2(-43),"admission");
  test(B::pow2(-50)<B(121)/100*(B::pow2(-50)-B::pow2(-76)),"cost");
  cout << "PASS" << endl;
}
} // namespace
int main() {
  try {
    bits = 224;
    degree = 46;
    variational = 28;
    fraction = .04;
    test(fegetround() == FE_TONEAREST, "rounding");
    certificate();
  } catch (const exception &e) {
    cerr << e.what() << endl;
    return 1;
  }
}
