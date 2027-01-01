#include "strong.inc"
I limit=dy(.70),cut=dy(-.11);
#include "sm.inc"
I corner=dy(-.01), boost=Q(19,10);
I sbound(I t,I s0){return z(t)-(plimit(t)-boost*s0)*s0/r(t);}
void enter(I x0){
 I sin0=rt(1-sq(x0));
 assert(2*boost*sin0<plimit(cut));
 for(int i=-1100;i<-100;i++){
  I T=hull(dy(i/10000.),dy((i+1)/10000.));
  I X=hull(x0,1),Z=hull(0,sin0), xx=y(T),rr=r(T), c=S*rr*X/2;
  I q=1+xx/2;
  I pk=1/rt(1-xx), pm=1/rt(q-c), pp=1/rt(q+c);
  I fs=(sq(rr)*cube(pk)-(sq(rr)/2+xx*c)*cube(pm)-(sq(rr)/2-xx*c)*cube(pp))/2;
  I ft= -S*rr*Z*(cube(pm)-cube(pp))/4;
  I p=-plimit(T)+boost*Z;
  I U=fs+p*ft;
  assert(p<0&&U<0);
  I A=2*(pk+pm+pp)*(1-1/H);
  I test=(1+sq(p))*(xx-U/A)-5*p*(1-sq(T))/2-boost*X;
  if(!(test>0)){printf("angle issue t%g value %g\n",T.f(),test.f());exit(1);}
 }
 assert(reach(hull(cut,corner),hull(3/H,B)));
 printf("endpoint projection boxes %lld maxdepth %d\n",rtests,rmax);fflush(stdout);
}
int ns=1600;
void assumptions(I x0){
 assert(B<Q(26,10)&&B>Q(19,10));assert(x0>dy(.99)&&x0<1); assert(H*B<1/rt(Q(13,1000))+2/rt(2));
 assert(1/rt(1-y(limit))+2/rt(1+y(limit)/2)>H*B);
 I R=r(cut),Y=y(cut);
 assert(Y>Q(-1,2));
 I q=1+Y/2-S*R*x0/2;
 assert(q>0 && 1/rt(q)+1/rt(2)+1/rt(Q(3,2))>H*B);
}
A start(bool back,I x0){
 A w;
 I X=hull(x0,1); I sin0=rt(1-sq(x0));
 for(int j=-ns;j<=ns*83/100;j++){
   I t=dy(double(j)/ns);
   I g;
   if(j==-11*ns/100)assert(t.l==cut.l);
   assert(t.mag().h<=N && t.l==t.h);
   if(j>-11*ns/100) assert(t>w.back().t);
   if(t<cut) g=mn(dy(.14),(back?sbound(cut,sin0).lo():z(cut).lo()-(1-x0))-2*(t-cut));
   else if(!back){
    g=z(t).lo()-(1-x0)-dy((t.f()>.49?80.:3.)/(ns*ns));
    if(j>-11*ns/100){
     I a=hull(w.back().t,t);
     assert(K(a,X,z(a)-(1-X),true)+X+z(a)>0);
     assert((t-w.back().t)<dy(1.001/ns));
    }
   }else if(t.h<=corner.l){
    g=sbound(t,sin0).lo()-dy(3./(ns*ns));
    assert(g<z(t)&&t.l==t.h);
    if(j>-11*ns/100)assert(t-w.back().t<dy(1.001/ns));
   }else{
    I l=w.back().t,b=w.back().g,T=hull(t,l);
    g=b;
    for(int k=0;k<15;k++){
      I h=hull(g,b);
      I co=cc(T,X,h),kt=K(T,X,h);
      if(!(co>0)){printf("start c %g %g\n",t.f(),b.f());exit(1);}
      if(co*((g-b)/(t-l))<kt)break;
      assert(k<14);
      g=(b+(t-l)*mn(0,kt/co-dy(.0001))).lo();
    }
   }
   w.push_back({t,g});
 }
 return w;
}
void slope(A& a){
 for(int i=1;i<a.size();i++){
    I t=a[i].t;
    I L=t<0?15:(t<dy(.5)?8:65);
    a[i].g=mn(a[i].g,a[i-1].g+L*(t-a[i-1].t));
 }
 for(int i=a.size()-2;i>=0;i--){
    I t=a[i].t;
    I L=t<0?15:(t<dy(.5)?8:65);
    a[i].g=mn(a[i].g,a[i+1].g+L*(a[i+1].t-t));
 }
}
void remesh(A& a,const A& m){
 a.clear();
 I d=dy(1./ns);
 for(int i=0;i<m.size();i++){
  P p=m[i];
  assert(p.g.mag()<16 && p.t.mag()<dy(1.0001));
  if(i==0){a.push_back(p);continue;}
  assert(m[i-1].t<p.t);
  if(p.t-a.back().t<dy(.4/ns)&&i+1<m.size()&&m[i+1].t-a.back().t>dy(.4/ns)){
   I loss=mx(0,curve(a.back(),m[i+1],p.t)+pt(3)-p.g);
   a.back().g=a.back().g-loss;
   ++i;
   p={m[i].t,m[i].g-loss};
  }
  P old=a.back();
  if(p.t-old.t>dy(1.6/ns)){
    I t=(p.t+old.t).lo()/2;t=t.lo();
    a.push_back({t,curve(old,p,t)});
  }
  a.push_back(p);if(p.t>dy(.833)) break;
 }
 assert(a.back().t>limit);
 if(a.back().t<dy(.829)){
   a.push_back({a.back().t+d,mn(10,a.back().g+64*d)});
 }
 slope(a);
}
long long checks=0;
A evolve(I x,bool back,double k){
 A a=start(back,x),m;
 vector<I> c,v,nu;
 int j=0;
 while(x>0){
   I beta=1-sq(x);
   I x1=dy(max(0.,x.f()-k*beta.f()/ns));
   I h=(x-x1)/beta;
   assert(h>0&&h<dy(.01));
   I X=hull(x,x1);
   int n=a.size();
   m.resize(n);c.resize(n);v.resize(n);nu.resize(n);
   for(int i=0;i<n;i++){
     auto [t,g]=a[i];
     I C=cc(t,x,g);
     m[i].t=(t+h*C).lo();
     c[i]=(m[i].t-t)/h;
     assert((c[i]-C).mag()<dy(.000001));
     v[i]=mn(t<dy(-.45)?dy(.3):I(4),K(t,x,g)).lo();
   }
   for(int it=0;it<10;it++){
     bool passed=true;
     for(int i=0;i<n;i++){
       m[i].g=(a[i].g+h*v[i]).lo();
       nu[i]=(m[i].g-a[i].g)/h;
     }
     for(int i=0;i+1<n;i++){
       checks++;
       auto l=a[i],r=a[i+1],L=m[i],R=m[i+1];
       assert(r.t>l.t&&R.t>L.t&&L.t.mag().h<=N&&R.t.mag().h<=N);
       I T=hull(hull(l.t,r.t),hull(L.t,R.t)), G=hull(hull(l.g,r.g),hull(L.g,R.g));
       I Q=K(T,X,G).lo();
       if(Q>0) Q=(Q*(1-2*h)).lo();
       I Z=mx(((r.g-l.g)/(r.t-l.t)).mag(),((R.g-L.g)/(R.t-L.t)).mag());
       I M=mx(c[i].mag(),c[i+1].mag());
       I W=mx(nu[i].mag(),nu[i+1].mag()),d=r.t-l.t;
       I err=h*((3+2*G.mag())*M+W/2+beta/2)+3*(1+G.mag())*sq(d)+d*(r.g-l.g).mag()+dy(.000001);
       I cap=(Q-err*Z).lo();
       if(!(nu[i]<cap&&nu[i+1]<cap)){
         if(it==9){printf("bad %d k%d %d %.5f g%.6g speed%.6g bound%.6g %.6g\n",back,j,i,l.t.f(),l.g.f(),nu[i].f(),cap.f(),nu[i+1].f());exit(1);}
         passed=false;
         I vnew=cap-dy(.000002);
         v[i]=mn(v[i],vnew);v[i+1]=mn(v[i+1],vnew);
       }
     }
     if(passed) break;
   }
   assert(m.front().t.l==-N&&m.back().t>limit); remesh(a,m);
   x=x1;
   j++;
 }
 printf("barrier %d %d steps %zu knots\n",int(back),j,a.size());fflush(stdout);
 return a;
}
int main(int argc,char**argv){
 ns=argc>1?atoi(argv[1]):1000;
 assert(ns>=500&&ns<=10000&&ns%100==0);
 double k=argc>2?atof(argv[2]):1;
 I x0=dy(1-(argc>3?atof(argv[3]):.00025));
 if(argc>4)B=Q(atoi(argv[4]),1000); if(argc>5){int e=atoi(argv[5]); H=Q(2000,1000-e); pot=Q(2000,1000+e); assert(pot*B>3 && pot*(2-pot)*sq(B)<9);}
 assumptions(x0);enter(x0);
 auto f=evolve(x0,false,k);auto b=evolve(x0,true,k);
 I value=99,at;
 auto eval=[&](const A& t){size_t i=0;while(i+1<t.size()&&t[i+1].t<limit)i++;assert(i+1<t.size());return curve(t[i],t[i+1],limit);};
 value=eval(f)+eval(b);at=limit;
 for(int u=0;u<2;u++){
  int j=0;
  for(P p:f){
    if(p.t>limit)break;
    while(b[j+1].t<p.t) j++;
    I v=p.g+curve(b[j],b[j+1],p.t);
    if(v<value)value=v,at=p.t;
  }

  swap(f,b);
 }
 printf("bound %.12f at %.5f exact %lld / 2^41 evaluations %lld\n",value.f(),at.f(),(long long)value.l,checks);fflush(stdout); return value>0?0:1;
}
