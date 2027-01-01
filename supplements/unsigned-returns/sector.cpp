// Fixed 4D box at I'=0, relative Cartesian verification in both time directions.
#define main witness_program
#include "arc.cpp"
#undef main
namespace {
B dI(const State& z){
 B p;
 for(int k=0;k<3;k++)p=p+frame(z,k,0)*frame(z,k,4)+frame(z,k,1)*frame(z,k,5);
 return 2*p/3;
}
State initial(int sign_t){
 const B d=B::pow2(-90);
 auto input=[&](const char* q){return B::parse(q).extra(d);};
 B u=input(".3842468139663118"),c=input(".01062044194912403");
 B U=input("3.6769018312602"),s=input("-.007668010618564461");
 B h=sqrt(1-sq(u)),l=sqrt(1-sq(c)),m=sqrt(1-sq(s));
 B r=sqrt(B(3))*u*h*c,a=B(3)/2-sq(u);
 B f=1/(sqrt(B(2))*u)+1/sqrt(a-r)+1/sqrt(a+r);
 B R=f/U,V=sign_t*sqrt(2*(U-1));
 B X=sqrt(B(2))*R*u,Y=sqrt(B(3)/2)*R*h;
 B v=sqrt(B(2))*h*V,w=-sqrt(B(3)/2)*u*V;
 B vx=v*(c*s-l*m),vy=v*(l*s+c*m);
 return {-Y-X*c/2,-X*l/2,-Y+X*c/2,X*l/2,
         -w*s-vx/2,-w*m-vy/2,-w*s+vx/2,-w*m+vy/2};
}
int nodes=0;
string marks;
struct Point {B t,u,p;};
vector<Point> ev;
int dir;
void mark(const State& a,const State& b,const State& z,B t,B h,int depth){
 test(depth<32,"subdivision limit");
 B u=sum_inverse(z);
 int left=sign(alpha(a)),right=sign(alpha(b));
 bool changed=left!=right,possible=!sign(alpha(z));
 test(left&&right,"endpoint zero?");
 test(!changed||possible,"lost mark");
 if(!(B(2000)/1497<u&&u<B(2000)/503)||
    (possible&&!sign(rate(z)))||(changed&&B::pow2(-22)<h)){
   Series series;
   State mid,tail,z1,z2;
   B half=h/2;
   series.evaluate(a,half,&mid,nullptr,false);series.evaluate(z,half,&tail,nullptr,true);
   for(int i=0;i<8;i++)mid[i]=mid[i].extra(tail[i].upperabs());
   tube(z1,a,(half/2).extra(half/2));
   tube(z2,mid,(half/2).extra(half/2));
   mark(a,mid,z1,t,half,depth+1);
   mark(mid,b,z2,t+half,half,depth+1);
   return;
 }
 if(changed){
  test(sign(rate(z))==right,"transversality");
  int c=middle(z);marks.push_back('0'+c);
  ev.push_back({dir*(t+(h/2).extra(h/2)),u,dir*dI(z)});
 }
 nodes++;
}
}
int main(){
 try{
   test(fegetround()==FE_TONEAREST,"rounding");
   bits=272;degree=44;variational=28;fraction=.035;
   for(int sense : {-1,1}){
     dir=sense;
     State zero{},seed=initial(dir);
     test(!sign(dI(seed))&&!sign(binding(seed)-1),"initial necessary conditions");
     Trajectory tr(seed,zero);
     B t=0,T=B(201)/10;
     while(true){
       B rem=T-t;
       bool last=rem.approx()<tr.scale()*1.04;
       B h=last?rem:B::dbl(tr.scale());
       test(h.positive()&&tr.chain.steps<5000,"time");
       State a=tr.range(),z;
       tube(z,a,(h/2).extra(h/2));
       tr.step(h);
       mark(a,tr.range(),z,t,h,0);
       t=t+h;
       if(last)break;
     }
     cout<<"direction "<<dir<<" steps "<<tr.chain.steps<<" nodes "<<nodes<<"\n";
     if(dir<0){reverse(ev.begin(),ev.end());reverse(marks.begin(),marks.end());}
     bool escaped=false;
     for(int i=0;i<300;i++){
       B h=B::dbl(tr.scale());tr.step(h);t=t+h;
       B u=sum_inverse(tr.range());
       if(B(200)/47<u){
         test(t<B(41)/2,"exit time");
         cout<<"exit at "<<(dir*t).show(12)<<" U "<<u.show(14)<<"\n";escaped=true;break;
       }
     }
     test(escaped,"exit not observed");
   }
   cout<<marks<<"\n";
   test(marks=="32323123131321323231231313","unexpected word");
   for(size_t j=0;j<ev.size();j++){
     auto &x=ev[j];
     cout<<j<<" "<<marks[j]<<" "<<x.t.show(10)<<" "<<x.u.show(9)<<" "<<x.p.show(9)<<"\n";
     if(j>=14){
       test(B(9)/100<abs(x.p-ev[j-14].p),"inertia seam");
       test(B(7)/10000<abs(x.u-ev[j-14].u),"potential seam");
     }
   }
   cout<<"26 events, 12 seams. Full segment cost < 497/1000. Both exits > 53/100\n";
 }catch(const exception& e){cerr<<e.what()<<"\n";return 1;}
}
