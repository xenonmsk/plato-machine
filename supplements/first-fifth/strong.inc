// Dyadic arithmetic, no floating decision in inequalities.
#include <cstdint>
#include <cassert>
#include <algorithm>
#include <cmath>
#include <vector>
#include <cstdio>
#include <cstdlib>
#ifdef NDEBUG
#error Need assertions
#endif
using namespace std;
using Z=int64_t;
using W=__int128;
constexpr int qbit=41;
constexpr Z N=Z(1)<<qbit;
constexpr Z Max=Z(1)<<59;
static_assert(W(-3)>>1==-2);
Z fl(W a){W q=a>>qbit;assert(-Max<q&&q<Max);return q;}
Z divl(W a,Z b){assert(b>0);W q=a/b-(a<0);assert(-Max<q&&q<Max);return q;}
Z sqrlo(Z x){
 assert(x>=0);W z=W(x)*N;
 Z t=sqrt(double(z));
 while(W(t)*t>z)t--;while(W(t+1)*(t+1)<=z)t++;return t;
}
struct I{
 Z l,h;
 I():l(0),h(0){}
 I(int v):l(Z(v)*N),h(l){assert(l>-Max&&l<Max);}
 I(Z a,Z b):l(a),h(b){assert(a<=b && a>-Max && b<Max);}
 I lo()const{return {l,l};} I hi()const{return {h,h};}
 I mag()const{return {max(-l,h),max(-l,h)};}
 double f()const{return double(l)/N;}
};
I Q(int a,int b){return {divl(W(a)*N,b),-divl(-W(a)*N,b)};}
I pt(Z v){return {v,v};}
I dy(double v){assert(abs(v)<16000);return pt(llround(v*N));}
I operator+(I a,I b){return {a.l+b.l,a.h+b.h};}
I operator-(I a,I b){return {a.l-b.h,a.h-b.l};}
I operator-(I a){return {-a.h,-a.l};}
I operator*(I a,I b){
 if(a.l>=0&&b.l>=0)return {fl(W(a.l)*b.l),-fl(-W(a.h)*b.h)};
 W l=W(a.l)*b.l,h=W(a.h)*b.h,s=W(a.l)*b.h,t=W(a.h)*b.l;
 return {fl(min({l,h,s,t})),-fl(-max({l,h,s,t}))};
}
I operator/(I a,I b){
 return {divl(W(a.l)*N,a.l>=0?b.h:b.l),-divl(-W(a.h)*N,a.h>=0?b.l:b.h)};
}
I operator/(I a,int n){assert(n>0);return {a.l/n-(a.l<0),a.h/n+(a.h>0)};}
I sq(I a){if(a.l>=0||a.h<0)return a*a;return {0,(a.mag()*a.mag()).h};}
I cube(I a){return a*sq(a);}
I rt(I a){return {sqrlo(a.l),sqrlo(a.h)+1};}
I mx(I a,I b){return {max(a.l,b.l),max(a.h,b.h)};}
I mn(I a,I b){return {min(a.l,b.l),min(a.h,b.h)};}
I hull(I a,I b){return {min(a.l,b.l),max(a.h,b.h)};}
bool operator<(I a,I b){return a.h<b.l;}
bool operator>(I a,I b){return b<a;}
I y(I t){auto f=[](I t){return 2*t/(1+sq(t));};return hull(f(t.lo()),f(t.hi()));}
I r(I t){auto q=sq(t);return (1-q)/(1+q);}
I z(I t){return 2*t/(1-sq(t));}
I cc(I t,I x,I g){return (1-sq(t))*(y(t)*x-r(t)*g)/2;}
I B=2,H=Q(4002,1000),S=rt(3),pot=Q(1,1);
I K(I t,I x,I g,bool initial=false){
 I Y=y(t),R=r(t),d=S*R*x/2,q=1+Y/2;
 I u=1/rt(1-Y),v=1/rt(mx(q-d,Q(13,1000))),w=1/rt(q+d),f=u+v+w;
 I U=cube(u),V=cube(v),Z=cube(w),l=S*g;
 I n=(V+Z-2*U+l*(V-Z)).lo();
 I F=mx(f.lo(),3);I lower=mx(2*(F-B),F-pot*(2-pot)*sq(B)/F); I A=n<0?lower:2*(f.hi()-f.hi()/H);
 I W=initial?1+x+(1-x)*sq(R-Y):1-sq(x)+sq(g*R-Y*x);
 return R*W*n/(4*A);
}
struct P{I t,g;};
using A=vector<P>;
I curve(P l,P h,I x){
 assert(l.t<h.t);
 W v=W(x.l-l.t.l)*(h.g.l-l.g.l);
 return pt(l.g.l+divl(v,h.t.l-l.t.l));
}
