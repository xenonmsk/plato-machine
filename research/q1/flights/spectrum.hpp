// Supplementary inequalities for the least-period spectrum.
// Call once per pair (s,a), in order (s,a,0) = (p,g), (s,a,1) = (q,f).
// Arc and Bound are the input and signed derivative output of one verified leg.
// All indices in this file are zero-based.
void spectrum_check(const Arc& p, const Bound& g, const Arc& q, const Bound& f) {
  auto check_leg = [](const Arc& u, const Bound& b) {
    // Each row's entire weighted error is allowed in a single entry here.
    auto h = [&](int j,int k) {
      I v = b.slope[j][k] + I(-b.err[j],b.err[j])*recip(I(u.w[k]));
      need(v.valid());
      return v;
    };
    // Symmetry follows analytically from the action. Test one triangle.
    need(h(0,0).inside(I(28,29)) && h(0,1).inside(I(-4,-3)));
    need(h(1,1).inside(I(18,19)));
    for(int k : {2,3}) {
      I d=h(k,k);
      need(d.l>rational(1135,1000).r && d.r<rational(1145,1000).l);
    }
    need(h(2,3).mag()<rational(2,1000).l);
    I a=h(0,3), b2=h(1,3);
    need(a.l>rational(5,1000).r && a.r<rational(7,1000).l);
    need(b2.l>rational(25,1000).r && b2.r<rational(30,1000).l);
    for(int j : {0,1})
      need((I(6)*I(h(j,2).mag())).r<h(j,3).l);
  };
  check_leg(p,g);
  check_leg(q,f);
  need((p.turn==4 || p.turn==1) && q.turn==p.turn);
  for(int k : {2,3}) need(p.a[k]==q.a[k] && p.w[k]==q.w[k]);
  // At the same Y the displacement from the Y centre is common.
  // X displacements are independent. Allow the full tangent error twice.
  for(int j : {2,3}) {
    I h=g.center[j]-f.center[j]+I(-g.err[j],g.err[j])+I(-f.err[j],f.err[j]);
    for(int k : {0,1})
      h=h+g.slope[j][k]*I(-p.w[k],p.w[k])-f.slope[j][k]*I(-q.w[k],q.w[k]);
    for(int k : {2,3})
      h=h+(g.slope[j][k]-f.slope[j][k])*I(-p.w[k],p.w[k]);
    I v=h*I(1000000000000LL);
    need(v.valid());
    if(j==2) need(v.mag()<17);
    else need((p.turn==4 ? v : -v).inside(I(140,175)));
  }
}
