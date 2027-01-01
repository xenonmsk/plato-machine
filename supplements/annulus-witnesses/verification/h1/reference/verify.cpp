#include <gmpxx.h>
#include <array>
#include <iostream>
#include <algorithm>
#include <cassert>
#include <string>
using namespace std;
// Endpoints are integers in units of 2^-240. All acceptance tests use integers.
using Z=mpz_class;
const Z S=Z(1)<<240;
Z fl(Z x,const Z& n){mpz_fdiv_q(x.get_mpz_t(),x.get_mpz_t(),n.get_mpz_t());return x;}
Z ce(Z x,const Z& n){return -fl(-x,n);}
struct I{
 Z l=0,r=0;
 I(){}
 I(Z a,Z b):l(a),r(b){assert(l<=r);}
 I(long n):l(S*n),r(l){}
 I(string s){
   int i=s.find('.');assert(i>=0);
   Z d=1;for(int j=i+1;j<int(s.size());++j)d*=10;
   s.erase(i,1);Z a=Z(s,10)*S;l=fl(a,d);r=ce(a,d);
 }
 I pad(Z d)const{return I(l-d,r+d);}
 Z mag()const{return max(Z(-l),r);}
};
I operator+(const I&a,const I&b){return I(a.l+b.l,a.r+b.r);}
I operator-(const I&a,const I&b){return I(a.l-b.r,a.r-b.l);}
I operator-(const I&a){return I(-a.r,-a.l);}
I operator*(const I&a,const I&b){
 Z t[]={a.l*b.l,a.l*b.r,a.r*b.l,a.r*b.r};
 return I((*min_element(t,t+4))>>240,-((-*max_element(t,t+4))>>240));}
I operator/(const I&a,int n){assert(n>0);return I(fl(a.l,n),ce(a.r,n));}
I inv(I a){assert(a.l>0);return I(fl(S*S,a.r),ce(S*S,a.l));}
// Two separate builds are needed for EACH orbit: point and derivative.
#ifdef EIGHT
constexpr int N=64,K=10,k=31;
const Z radius=I(string("0.00000000001")).l;
#else
constexpr int N=512,K=30,k=501;
const Z radius=I(string("0.00000000000000000001")).l;
#endif
#ifdef POINT
constexpr int m=1;
#else
constexpr int m=4;
#endif
// Value and, unless POINT, three derivatives.
struct D{
 I d[m];
 D(){}
 D(I a){d[0]=a;}
 I val()const{return d[0];}
};
D operator+(const D&a,const D&b){D c;for(int i=0;i<m;i++)c.d[i]=a.d[i]+b.d[i];return c;}
D operator-(const D&a,const D&b){D c;for(int i=0;i<m;i++)c.d[i]=a.d[i]-b.d[i];return c;}
D operator-(const D&a){return D()-a;}
D operator*(const D&a,const D&b){
 D c(a.d[0]*b.d[0]);for(int i=1;i<m;i++)c.d[i]=a.d[0]*b.d[i]+a.d[i]*b.d[0];return c;}
D operator/(const D&a,int n){D c;for(int i=0;i<m;i++)c.d[i]=a.d[i]/n;return c;}
D recip(const D&a){I v=inv(a.val());D c(v);for(int i=1;i<m;i++)c.d[i]=-v*v*a.d[i];return c;}
using Row=array<D,15>;
using Jet=array<Row,K+1>;
D conv(D*x,D*y,int k){D c;for(int j=0;j<=k;j++)c=c+x[j]*y[k-j];return c;}
// One time step: polynomial Newton field lifted with inverse distances.
void jet(Jet&Y, const Row&start,const D&h,int n){
 Y[0]=start;D table[3][8][K];
 for(int k=0;k<n;k++){
   auto &v=Y[k];Row z;
   for(int i=0;i<6;i++)z[i]=v[6+i];
   for(int e=0;e<3;e++){
     int i=e==2?2:0,j=e?4:2;
     auto&[x,u,p,q,w,w2,w3,d]=table[e];
     x[k]=v[i]-v[j];u[k]=v[i+1]-v[j+1];
     p[k]=v[i+6]-v[j+6];q[k]=v[i+7]-v[j+7];
     w[k]=v[12+e];w2[k]=conv(w,w,k);w3[k]=conv(w,w2,k);
     d[k]=conv(x,p,k)+conv(u,q,k);
     auto a=conv(w3,x,k),b=conv(w3,u,k);
     z[i+6]=z[i+6]-a; z[j+6]=z[j+6]+a;
     z[i+7]=z[i+7]-b; z[j+7]=z[j+7]+b;
     z[12+e]=-conv(w3,d,k);
   }
   for(int i=0;i<15;i++)Y[k+1][i]=z[i]*h/(k+1);
 }
}
I span(0,S);
// Strict inclusion for both the orbit and its parameter derivatives.
Row tube(const Row&y,const D&h){
 Row b=y;Jet z;
 for(int r=0;r<32;r++){
  jet(z,b,h,1);bool ok=true;
  for(int i=0;i<15;i++)for(int j=0;j<m;j++){
    I& v=b[i].d[j];I p=y[i].d[j]+span*z[1][i].d[j];
    if(p.l<=v.l || p.r>=v.r){
     ok=false;v=I(min(p.l,v.l),max(p.r,v.r)).pad((p.r-p.l)/8+1000);
    }
  }
  if(ok)return b;
 }
 throw "tube";
}
I area(const Row&y){return y[0].val()*y[3].val()-y[1].val()*y[2].val();}
int sign(I a){return (a.l>0)-(a.r<0);}
double est(Z z){return z.get_d()/S.get_d();}
int main(){
#ifdef NDEBUG
#error assertions required
#endif
 Z rad=m==1?Z(0):radius;
 auto var=[&](string s,int i){D a(I(s).pad(rad));if(i<m)a.d[i]=I(1);return a;};
#ifdef EIGHT
 D p=var("0.347116888118926",1),q=var("0.532724945388037",2);
 D h=var("0.527159498577189",3)/N;
 D one(I(1));
 Row y={-one,D(),D(),D(),one,D(),p,q,-p-p,-q-q,p,q,one,one/2,one};
#else
 D a(I(string("-1.815592806844632")));
 D b=var("-0.62516013346438118994280869885882257662",1);
 D c=var("0.166518933575563919534374016328945445268",2);
 D T=var("4.99680804275260499653768867566681376854",3),h=T/N;
 D g=-a-b;
 Row y={a,D(),b,D(),g,D(),D(),(b-g)*c,D(),(g-a)*c,D(),(a-b)*c,recip(b-a),recip(g-a),recip(g-b)};
 assert(a.val().r<b.val().l && b.val().r<g.val().l);
#endif
 I H=y[12].val()+y[13].val()+y[14].val();
 for(int i=6;i<12;i++)H=H-y[i].val()*y[i].val()/2;
 assert(H.l>0);
 string word;
 bool aboveHalf=false;
 for(int step=0;step<N;step++){
  Jet Y,B;Row box=tube(y,h),next;
  jet(Y,y,h,K-1);jet(B,box,h,K);
  // Remainder of order K on the entire tube.
  Row V=B[K];
  next=V;
  I U=V[12].val()+V[13].val()+V[14].val();
  for(int j=K-1;j>=0;j--){
   U=U*span+Y[j][12].val()+Y[j][13].val()+Y[j][14].val();
   for(int i=0;i<15;i++){
    next[i]=next[i]+Y[j][i];
    V[i].d[0]=V[i].val()*span+Y[j][i].val();
   }
  }
  for(int i=12;i<=14;i++)assert(V[i].val().l>0);
  assert(2000*H.r<(1000+k)*U.l && 2000*H.l>(1000-k)*U.r);
  if((next[12].val()+next[13].val()+next[14].val()).l>4*H.r)aboveHalf=true;
  // Interior sign changes have unique, transverse roots. Boundary zero at t=0 only.
  int s=sign(area(y)),t=sign(area(next));assert(t && (step==0||s));
  if(!sign(area(V))){
   I rate=V[6].val()*V[3].val()+V[0].val()*V[9].val()-V[7].val()*V[2].val()-V[1].val()*V[8].val();
   assert(sign(rate));
   if(s!=t){
    int label=0; // the smallest inverse distance is opposite the middle body
    for(int l=0;l<3;l++){
     int j=12+(2-l);
     if(V[j].val().r<min(V[12+(3-l)%3].val().l,V[12+(4-l)%3].val().l))label=l+1;
    }
    assert(label);word+=char('0'+label);
   }
  }
  y=next;

 }
#ifdef EIGHT
 assert(word=="2");
 auto x=y[0]-y[2],z=y[1]-y[3];
 D F[3]={y[4]*x+y[5]*z,y[4]*y[10]+y[5]*y[11],x*(y[6]-y[8])+z*(y[7]-y[9])};
 string A[3][3]={{"0.20059799","0.58859259","-0.11919043"},
   {"-0.19770950","0.00375493","0.29487579"},{"0.26267657","-0.40490627","0.03806947"}};
#else
 assert(word=="2123" && aboveHalf);
 assert(sign(y[2].val()) && sign(y[3].val()));
 auto x=y[0]-y[4],z=y[1]-y[5];
 D F[3]={y[2]*x+y[3]*z,y[2]*y[8]+y[3]*y[9],x*(y[6]-y[10])+z*(y[7]-y[11])};
 string A[3][3]={{"3.36267078225","-1.41710823422","-1.69753182038"},{"-0.39743386604","0.20454150873","0.20480713251"},{"-8.64051611119","3.94638412869","4.57209042806"}};
#endif
 for(int i=0;i<3;i++){
  Z u=0; // bound one row of A F(center) or Id - A DF(cube)
  for(int j=m==1?0:1;j<m;j++){
   I q(i+1==j?1:0);
   for(int k=0;k<3;k++)q=q-I(A[i][k])*F[k].d[j];
   u+=q.mag();
  }
  cout<<i<<" "<<est(u)<<" "<<u<<endl;
  if(m==1)assert(u*4<radius);
  else assert(u*2<S);
 }
 cout<<"PASS "<<m<<" "<<word<<" "<<k<<endl;
}
