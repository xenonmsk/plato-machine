// A single interval proof of a globally collision-free word.
// The unit-base shape parameters are ratios of Heron deficits.
#include "chart.hpp"
#include <string>
#include <cstdlib>
#include <cstdio>
#include <cfenv>
using namespace std;
static void print(const char *what,const Model &x){printf("%s [%a,%a]\n",what,x.lo(),x.hi());}
static bool tail(const State &u,const Weights &w,int edge) {
   auto one=Model::fixed(1),beta=w[2].inv();
   auto dt=beta.root(),v=u[6]*dt,rho=(u[7]-.5*(u[6]*u[6]))*beta;
   if(!(rho.lo()>5) || !(v.lo()>0))return false;
   array<Model,3> a,p,d,q;
   auto T=one,Tp=Model::fixed(0),D=one;
   for(int j=0;j<3;++j){
      auto k=j==2?one:w[j].root();
      a[j]=u[j]*k;p[j]=u[j+3]*k*dt;
      auto aa=a[j]*a[j];T=T+aa*aa;Tp=Tp+4*(aa*a[j]*p[j]);D=D*(one-aa);
   }
   auto inv=T.inv(),J=D*inv*inv,root=(3*inv).root(),s=rho.root();
   for(int j=0;j<3;++j){
      d[j]=(one-a[j]*a[j])*root;q[j]=-2*(a[j]*p[j]*root)-.5*(d[j]*Tp*inv);
   }
   auto l=(1.5*one-.75*(d[2]*d[2])).root(),L=rho*l,b=rho*d[2];
   auto V=(v*l-.75*(d[2]*q[2]*(2*J*l).inv()))*s.inv();
   auto X=.5*(d[0]*d[0]-d[1]*d[1]),Xp=d[0]*q[0]-d[1]*q[1];
   auto Y=6*(a[0]*a[1]*a[2]*inv),Yp=-1*(Y*Tp*inv);
   for(int k=0;k<3;++k)Yp=Yp+6*(p[k]*a[(k+1)%3]*a[(k+2)%3]*inv);
   auto ell=s*(X*Yp-Y*Xp)*(3*J).inv();
   // All comparisons use exact binary thresholds. 1 and 2 mark opposite faces.
   bool ok=(L.lo()>8 && L.hi()<9 && b.hi()<1 && V.lo()>1 && V.hi()<1.125 &&
            ell.lo()>39./256 && ell.hi()<45./256 && Y.hi()<0);
   if (edge==1)ok=ok && L.hi()<523./64 && V.hi()<1041./1024;
   if (edge==2)ok=ok && L.lo()>1039./128 && V.lo()>33./32;
   if(ok){print("L",L);print("b",b);print("V",V);print("ell",ell);}
   return ok;
}
static int sign0(const Model& m) { return m.lo()>0?1:(m.hi()<0?-1:0); }
static int proof(int i,int count,int edge,double h) {
   const double U=1./4096,y=3969*U,dy=0x1p-18;
   if(count!=40)return 12;
   double left=(841*8+i)*0x1p-15,right=(841*8+i+1)*0x1p-15;
   if(edge==1)left=right=841*U;
   if(edge==2)left=right=846*U;
   auto [u,w]=start(Model::range(left,right,1),Model::range(y-dy,y+dy,2));
   Tube q;
   string word;
   int unresolved=-1,first=0,dir=0;
   for(int n=1;n<=1200;++n){
       State old=u;
       step(u,w,h,q);
       int j=-1,sgn=0;
       for(int k=0;k<3;++k){
           if(q.lo[k]>0 || q.hi[k]<0)continue;
           if(j!=-1)return 5;
           j=k;sgn=q.lo[k+3]>0 ? 1:(q.hi[k+3]<0?-1:0);
           if(!sgn)return 6;
       }
       if(unresolved!=-1 && (j!=unresolved || sgn!=dir))return 7;
       if(j!=-1){
           if(unresolved==-1){
               first=sign0(old[j]);if(!first)return 8;
               unresolved=j;dir=sgn;
           }
           int last=sign0(u[j]);
           if(last){
               if(last!=first){
                   if(last!=dir)return 9;
                   word+=char('1'+j);
               }
               unresolved=-1;
           }
       }
       if(unresolved==-1 && word.size()>=13 && u[7].lo()>5 && tail(u,w,edge)) {
           printf("guard %d A=[%a,%a] B=[%a,%a] step=%a n=%d word=%s\n",edge,left,right,y-dy,y+dy,h,n,word.c_str());
           return word=="1232112121212"?0:10;
       }
   }
   return 11;
}
int main(int argc,char **argv){
   if(std::fegetround()!=FE_TONEAREST)return 99;
   dag();const int count=40;
   double h=argc>1?atof(argv[1]):.0625;
   if(h!=.0625 && h!=.09375)return 98;
   for(int n=-2;n<count;++n){
     int rc=0;
     try{rc=proof(max(n,0),count,max(-n,0),h);}
     catch(Bad e){rc=e.why;}
     if(rc){fprintf(stderr,"cell %d failed (%d)\n",n,rc);return rc;}
   }
   puts("verified");
   return 0;
}
