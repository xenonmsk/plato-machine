#pragma once
#ifdef __FAST_MATH__
#error No unsafe reassociation in the enclosure arithmetic
#endif
#include <array>
#include <cmath>
#include <cstdio>
#include <algorithm>
#include <limits>
#include <stdexcept>
// Interval Taylor model. z[0..14] in order by total degree then ascending Y power.
// z[15..22] multiply independent unit noises. r is an independent scalar remainder.
// Each stage rounds to nearest and inflates explicit error bounds.
using std::abs;
using std::array;
using std::max;
using std::min;
using std::sqrt;
using Real=double;
static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits==53);
constexpr int K=8,L=15,D=K+L;
constexpr Real BIG=1e100,SM=1e-245,RND=0x1p-44; // 512 unit roundoffs
inline Real up(Real x) {return x*(1+RND)+SM;}
inline Real dn(Real x) {return x-abs(x)*RND-SM;}
struct Bad {int why;};
struct Model {
 Real z[D],r,b[5],n;
 Real c() const{return z[0];}
 Real d() const{return up(b[0]+b[1]+b[2]+b[3]+b[4]);}
 Real lo() const{return dn(c()-d());}
 Real hi() const{return -dn(-c()-d());}
 void end(Real scale=0) {
   Real t=0;
   for(int i=L;i<D;++i)t+=abs(z[i]);
   r=up(r+RND*scale);
   b[0]=up(t+r);
   b[1]=up(abs(z[1])+abs(z[2]));
   b[2]=up(abs(z[3])+abs(z[4])+abs(z[5]));
   b[3]=up(abs(z[6])+abs(z[7])+abs(z[8])+abs(z[9]));
   b[4]=up(abs(z[10])+abs(z[11])+abs(z[12])+abs(z[13])+abs(z[14]));
   n=up(abs(z[0])+d());
   if(!(n>=0 && n<BIG && r>=0))throw Bad{51};
 }
 static Model fixed(Real a){Model v={};v.z[0]=a; v.end();return v;}
 static Model range(Real a,Real b,int index){
  Model v={};v.z[0]=0.5*(a+b);v.z[index]=0.5*(b-a);v.end((abs(a)+abs(b)));return v;
 }
 __attribute__((always_inline)) void addprod(const Model& __restrict a,const Model& __restrict b) {
   z[0]+=a.z[0]*b.z[0];
   for(int j=1;j<D;++j)z[j]+=a.z[0]*b.z[j]+a.z[j]*b.z[0];
   z[3]+=a.z[1]*b.z[1];
   z[4]+=a.z[1]*b.z[2]+a.z[2]*b.z[1];
   z[5]+=a.z[2]*b.z[2];
   z[6]+=a.z[1]*b.z[3]+a.z[3]*b.z[1];
   z[7]+=a.z[1]*b.z[4]+a.z[2]*b.z[3]+a.z[3]*b.z[2]+a.z[4]*b.z[1];
   z[8]+=a.z[1]*b.z[5]+a.z[2]*b.z[4]+a.z[4]*b.z[2]+a.z[5]*b.z[1];
   z[9]+=a.z[2]*b.z[5]+a.z[5]*b.z[2];
   z[10]+=a.z[1]*b.z[6]+a.z[3]*b.z[3]+a.z[6]*b.z[1];
   z[11]+=a.z[1]*b.z[7]+a.z[2]*b.z[6]+a.z[3]*b.z[4]+a.z[4]*b.z[3]+a.z[6]*b.z[2]+a.z[7]*b.z[1];
   z[12]+=a.z[1]*b.z[8]+a.z[2]*b.z[7]+a.z[3]*b.z[5]+a.z[4]*b.z[4]+a.z[5]*b.z[3]+a.z[7]*b.z[2]+a.z[8]*b.z[1];
   z[13]+=a.z[1]*b.z[9]+a.z[2]*b.z[8]+a.z[4]*b.z[5]+a.z[5]*b.z[4]+a.z[8]*b.z[2]+a.z[9]*b.z[1];
   z[14]+=a.z[2]*b.z[9]+a.z[5]*b.z[5]+a.z[9]*b.z[2];
   r+=abs(a.c())*b.r+abs(b.c())*a.r
     +a.b[0]*(b.b[0]+b.b[1]+b.b[2]+b.b[3]+b.b[4])
     +a.b[1]*(b.b[0]+b.b[4])
     +a.b[2]*(b.b[0]+b.b[3]+b.b[4])
     +a.b[3]*(b.b[0]+b.b[2]+b.b[3]+b.b[4])
     +a.b[4]*(b.b[0]+b.b[1]+b.b[2]+b.b[3]+b.b[4]);
 }
 friend Model operator*(const Model&a,const Model&b){
   Model q={};q.addprod(a,b);q.end(a.n*b.n);return q;
 }
 friend Model operator+(const Model&a,const Model&b){
   Model q;for(int j=0;j<D;++j)q.z[j]=a.z[j]+b.z[j];q.r=a.r+b.r;q.end((a.n+b.n));return q;
 }
 friend Model operator-(const Model&a,const Model&b){
   Model q;for(int j=0;j<D;++j)q.z[j]=a.z[j]-b.z[j];q.r=a.r+b.r;q.end((a.n+b.n));return q;
 }
 friend Model operator*(const Model&a,Real s){
   Model q;for(int j=0;j<D;++j)q.z[j]=s*a.z[j];q.r=abs(s)*a.r;q.end(a.n*abs(s));return q;
 }
 friend Model operator*(Real s,const Model&a){return a*s;}
 Model analytic(bool root)const{
  Real x=c(),w=d(); if(!(x>w && x>1e-9 && x<1e12))throw Bad{52};
  Model d=*this;d.z[0]=0;d.end();d=d*(1./x);
  Model ans;
  if(root){
    constexpr Real cf[]={1,0.5,-0.125,0.0625,-0.0390625};
    ans=fixed(cf[4]);
    for(int i=3;i>=0;--i) ans=fixed(cf[i])+d*ans;
  }else{
    ans=fixed(1);
    for(int i=0;i<4;++i)ans=fixed(1)-d*ans;
  }
  Real z=up(w/x),t=1;for(int i=0;i<=4;++i)t*=z;
  if(!(z<.95))throw Bad{53};
  ans.r+=up(t/dn(1-z));ans.end();return ans*(root?sqrt(x):1./x);
 }
 Model inv()const{return analytic(false);}
 Model root()const{return analytic(true);}
};
using State=array<Model,K>;
using Vec=array<Real,K>;
using Mat=array<Vec,K>;
inline Real dot(const Vec&a,const Vec&b){Real s=0;for(int i=0;i<K;++i)s+=a[i]*b[i];return s;}
inline Real norm1(const Vec&a){Real s=0;for(int i=0;i<K;++i)s+=abs(a[i]);return s;}
constexpr Vec wt={1,1,1,2,2,2,.5,.5};
inline void rotate(State &y) {
 // Columns of the linear noise matrix, in scaled variables.
 Mat Z,Q;
 for(int i=0;i<K;++i)for(int j=0;j<K;++j) Z[j][i]=y[i].z[L+j]*wt[i];
 for(int i=0;i<K;++i) {
   Vec a;Real d=0;
   for(int pass=-1;pass<K;++pass) {
     if(pass<0) a=Z[i]; else {a={};a[pass]=1;}
     Real base=dot(a,a);
     if(base<1e-90) continue;
     for(int rep=0;rep<2;++rep)
      for(int j=0;j<i;++j){Real s=dot(a,Q[j]);for(int k=0;k<K;++k)a[k]-=s*Q[j][k];}
     d=sqrt(dot(a,a));if(d>1e-10*sqrt(base))break;
   }
   if(!(d>1e-45))throw Bad{54};
   for(int k=0;k<K;++k)Q[i][k]=a[k]/d;
 }
 Real orth=0,worst=0;Vec wid;
 for(int i=0;i<K;++i) {
   Real e=0,b=0;
   for(int j=0;j<K;++j){
      e+=abs(dot(Q[i],Q[j])-(i==j))+RND*norm1(Q[i])*norm1(Q[j])+RND;
      b+=abs(dot(Q[i],Z[j]))+RND*norm1(Q[i])*norm1(Z[j])+abs(Q[i][j])*y[j].r*wt[j];
   }
   orth=max(orth,up(e));wid[i]=up(b);worst=max(worst,wid[i]);
 }
 if(!(orth<.001))throw Bad{54};
 for(int i=0;i<K;++i) {
   y[i].r=0;
   for(int j=0;j<K;++j)y[i].z[L+j]=Q[j][i]*up(wid[j]+2*orth*worst)/wt[i];
   y[i].end(20*worst/wt[i]);
 }
}
