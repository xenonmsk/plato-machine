#pragma once
#include "model.hpp"
#include <vector>
#include <cassert>
constexpr int N=12, CAP=120;
struct Poly{
 Model p[N+1]; Real total,tail;
 void norms() {
   Real s=0;for(int i=0;i<N;++i)s+=p[i].n;total=up(s);
 }
 Real omitted(const Poly &b)const{
   Real t=0,a=0;
   for(int i=1;i<N;++i) {a+=b.p[N-i].n; t+=p[i].n*a;}
   return up(t);
 }
};
inline Model conv(const Poly&a,const Poly&b,int n,int lo=0,int hi=1000) {
 Model m={}; Real s=0;
 for(int i=lo;i<=min(n,hi);++i){m.addprod(a.p[i],b.p[n-i]);s+=a.p[i].n*b.p[n-i].n;}
 m.end(s);return m;
}
enum Op { Fixed,Add,Sub,Scale,Mul,Recip,Sqrt };
struct Expr {Op op;int a,b;Real scalar;};
struct Pool {
 Poly value[CAP];Expr expr[CAP];int size;
 Pool():size(0){}
 void clear(){size=0;}
 int alloc(Op op,int a,int b,Real s=0) {
   int v=size++;if(v>=CAP)throw Bad{55};expr[v]={op,a,b,s};return v;
 }
 void coefficient(int from,int n) {
  for(int i=from;i<size;++i){
   auto [op,ia,ib,s]=expr[i];
   const Poly&a=value[ia];const Poly&b=value[ib]; Poly &q=value[i];Model &z=q.p[n];
   switch(op){
      case Fixed: if(!n)z=Model::fixed(s); else z={};break;
      case Add:z=a.p[n]+b.p[n];break;
      case Sub:z=a.p[n]-b.p[n];break;
      case Scale:z=a.p[n]*s;break;
      case Mul:z=conv(a,b,n);break;
      case Recip:z=n?(conv(a,q,n,1)*q.p[0])*(-1):a.p[0].inv();break;
      case Sqrt:if(!n)z=a.p[0].root();else z=(a.p[n]-conv(q,q,n,1,n-1))*q.p[0].inv()*.5;break;
   }
  }
 }
 void tails(int from) {
   for(int i=from;i<size;++i) {
    auto [op,ia,ib,s]=expr[i];
    const Poly&a=value[ia];const Poly&b=value[ib]; Poly &q=value[i];
    switch(op){
     case Fixed:q.tail=0;break;
     case Add:case Sub:q.tail=up(a.tail+b.tail);break;
     case Scale:q.tail=up(abs(s)*a.tail);break;
     case Mul:q.tail=up(a.omitted(b)+a.tail*(b.total+b.tail)+b.tail*a.total);break;
     case Recip:{
       Real rem=a.tail;for(int j=1;j<N;++j)rem+=a.p[j].n;
       Real lo=dn(a.p[0].lo()-up(rem));if(!(lo>.01))throw Bad{56};
       q.tail=up((a.omitted(q)+a.tail*q.total)/lo);break;
     }
     case Sqrt:{
       Real rem=0;for(int j=1;j<N;++j)rem+=q.p[j].n;
       Real lo=dn(2*q.p[0].lo()-2*up(rem));if(!(lo>.01))throw Bad{57};
       Real b0=up(a.tail+q.omitted(q));
       if(!(4.01*b0<lo*lo))throw Bad{58};
       q.tail=up(2*b0/lo);break;
     }
    }
   }
 }
};
static Pool pool;
struct Sym {
 int i;
 static Sym make(Op op,int a=0,int b=0,Real s=0){return Sym{pool.alloc(op,a,b,s)};}
 friend Sym operator+(Sym a,Sym b){return make(Add,a.i,b.i);}
 friend Sym operator-(Sym a,Sym b){return make(Sub,a.i,b.i);}
 friend Sym operator*(Sym a,Sym b){return make(Mul,a.i,b.i);}
 friend Sym operator*(Real s,Sym b){return make(Scale,b.i,0,s);}
 friend Sym operator*(Sym b,Real s){return s*b;}
 Sym inv()const{return make(Recip,i);}
 Sym root()const{return make(Sqrt,i);}
 static Sym fixed(Real x){return make(Fixed,0,0,x);}
};
using Weights=array<Model,3>; // X scaling squared, Y scaling squared, time scaling squared
template <class B> array<B,8> field(const array<B,8>&u,const array<B,3>&m) {
 const B &k=m[0],&l=m[1],&b=m[2];
 auto one=B::fixed(1);
 auto a=k*(u[0]*u[0]),d=l*(u[1]*u[1]),c=u[2]*u[2];
 auto sum=a+d+c,mean=sum*(1./3);
 auto da=a-mean,db=d-mean,dc=c-mean;
 auto norm=da*da+db*db+dc*dc, q=da*db*dc;
 auto T=one*(4./3)+norm,S=one*(4./3)-.5*norm,Dp=one*(8./27)-norm*(1./3)-q;
 auto inv=T.inv(),i2=inv*inv, Z=b*(T*(1./3)).root();
 auto E=u[7];
 auto GQ=(2./3)*(E*i2),J=Dp*i2, damping=J*u[6];
 auto GP=(2./3)*((Z*(one+3*(S*inv))-E*(one+4*(Dp*inv)))*i2);
 auto p2=k*(u[3]*u[3])+l*(u[4]*u[4])+u[5]*u[5];
 auto corr=.5*(sum-one)+(k*(u[0]*u[3])+l*(u[1]*u[4])+u[2]*u[5]);
 auto common=norm*GP-3*(q*GQ)-p2-corr;
 auto g=GP+GQ*(1./3);
 auto a0=(common+da*(da*GQ-g))*u[0]-damping*u[3];
 auto a1=(common+db*(db*GQ-g))*u[1]-damping*u[4];
 auto a2=(common+dc*(dc*GQ-g))*u[2]-damping*u[5];
 auto h=(2*E-u[6]*u[6])*J;
 return {u[3],u[4],u[5],a0,a1,a2,3*p2-h,3*(p2*u[6])};
}
static array<Sym,8> idx;
static void dag() {
 pool.clear(); array<Sym,8> u;array<Sym,3> m;
 for(auto &i:u)i=Sym::make(Fixed);
 for(auto &i:m)i=Sym::make(Fixed);
 idx=field(u,m);
}
struct Tube {Real lo[K],hi[K];};
struct Initial {State u;Weights w;};
static Initial start(Model A, Model B) {
 auto one=Model::fixed(1),S=one+A+B,inv=S.inv();
 auto s=inv.root();
 auto a=A*inv,b=B*inv,c=inv,P=a*b+b*c+c*a;
 auto k=(2./3*(one-P)).root();
 auto h=k*(one+P)*(S*S)*((one+A)*(one+B)).inv();
 return {{s,s,s,{},{},{},{},h},{A,B,(A+B)*inv}};
}
static long long calls=0;
static void step(State &y,const Weights &w,Real h,Tube &range) {
 ++calls;
 for(int j=0;j<K;++j)pool.value[j].p[0]=y[j];
 for(int j=0;j<3;++j){pool.value[K+j].p[0]=w[j];pool.value[K+j].tail=0;}

 for(int n=0;n<N;++n) {
   pool.coefficient(K+3,n);
   for(int j=0;j<K;++j)pool.value[j].p[n+1]=pool.value[idx[j].i].p[n]*(h/(n+1));
 }
 for(int j=0;j<pool.size;++j)pool.value[j].norms();
 Real last=0;for(int j=0;j<K;++j)last=max(last,pool.value[j].p[N].n);
 if(last>1e-4)throw Bad{59};
 Real tail=2*last+1e-20;
 Vec e;
 for(int attempt=0;;attempt++){
   for(int j=0;j<K;++j)pool.value[j].tail=up(pool.value[j].p[N].n+tail);
   pool.tails(K+3);
   Real need=0;for(int j=0;j<K;++j){e[j]=up(h/(N+1)*pool.value[idx[j].i].tail);need=max(need,e[j]);}
   if(need<=tail)break;
   if(!(need<1e-4)||attempt>=6)throw Bad{60};
   tail=2*need;
 }
 for(int j=0;j<K;++j) {
  const Poly&q=pool.value[j];
  Real dt=e[j]; Model endpoint=q.p[0];
  for(int n=1;n<=N;++n){dt+=q.p[n].n;endpoint=endpoint+q.p[n];}
  dt=up(dt);
  range.lo[j]=dn(q.p[0].lo()-dt);range.hi[j]=-dn(-q.p[0].hi()-dt);
  endpoint.r+=e[j];endpoint.end();y[j]=endpoint;
 }
 rotate(y);
}
