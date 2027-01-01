// One scalar boundary condition at the seventh event, on a continuum of slices.
#define main witness_program
#include "arc.cpp"
#undef main
namespace {
B dI(const State& z){
 B p;
 for(int k=0;k<3;k++)p=p+frame(z,k,0)*frame(z,k,4)+frame(z,k,1)*frame(z,k,5);
 return 2*p/3;
}
string word;
int nodes=0;
void segment(const State& a,const State& b,const State& z,B h,bool first,int depth){
 if(depth==34)cerr<<"nodes "<<nodes<<" h "<<h.show(8)<<" U "<<sum_inverse(z).show(9)<<" rates "<<rate(z).show(7)<<" word "<<word<<"\n";
 test(depth<35,"subdivision limit");
 int left=sign(alpha(a)),right=sign(alpha(b));
 bool changed=first||left!=right,possible=!sign(alpha(z));
 test((first?!left:left!=0)&&right,"endpoint zero?");
 test(!changed||possible,"lost mark");
 B u=sum_inverse(z);
 if(!(B(4000)/2999<u&&u<B(4000)/1001)||
    (possible&&!sign(rate(z)))||(changed&&B(1)/1000<h)){
   Series series;
   State mid,tail,z1,z2;
   B half=h/2;
   series.evaluate(a,half,&mid,nullptr,false);series.evaluate(z,half,&tail,nullptr,true);
   for(int i=0;i<8;i++)mid[i]=mid[i].extra(tail[i].upperabs());
   tube(z1,a,(half/2).extra(half/2));
   tube(z2,mid,(half/2).extra(half/2));
   segment(a,mid,z1,half,first,depth+1);
   segment(mid,b,z2,half,false,depth+1);
   return;
 }
 if(changed){
  test(sign(rate(z))==right,"transversality");
  word.push_back('0'+middle(z));
 }
 nodes++;
}
void branch(int face){
 B l0=B::parse(".29043048268690"),e=B::pow2(-45);
 B l=face==0? l0.extra(e) : l0+face*e;
 B U=B::parse("1.3666").extra(B::pow2(-69));
 B d=(1+1/(l*(1-l)))/U, a=l*d,b=d-a;
 B w=sqrt(2*(U-1)/(sq(a)+sq(b)+sq(d)));
 State seed{-d,0,-b,0,0,(b-a)*w,0,(-d-a)*w},zero{};
 Trajectory tr(seed,zero);
 B t=0,T=B::parse(face?"9.9931045":"9.99310");
 while(true){
   B rem=T-t;
   bool last=rem.approx()<tr.scale()*1.04;
   B h=last?rem:B::dbl(tr.scale());
   test(h.positive()&&tr.chain.steps<5000,"time");
   State a=tr.range(),z;
   if(!face)tube(z,a,(h/2).extra(h/2));
   tr.step(h);
   if(!face)segment(a,tr.range(),z,h,tr.chain.steps==1,0);
   t=t+h;
   if(last) break;
 }
 State x=tr.range(),z;
 B h=B::parse(face?".00000004":".00001");
 tube(z,x,(h/2).extra(h/2));
 B slope=rate(z),v=sum_inverse(z);
 test(sign(slope)&&B(4000)/2999<v&&v<B(4000)/1001,"end tube");
 B s=(0-alpha(x))/slope;
 test(s.positive()&&s<h,"root bracket");
 State contact;
 for(int i=0;i<8;i++)contact[i]=x[i]+field(z).f[i]*s;
 B p=dI(contact),du=derivatives(contact).first;
 cout<<"face "<<face<<" t "<<(t+s).show(14)<<" I' "<<p.show(12)<<" U' "<<du.show(12)<<"\n";
 test(B(64)/1000<du&&du<B(66)/1000,"missing seam distinction");
 if(face){
   test(sign(p)==-face,"radial signs");return;
 }
 test(word=="2123123"&&middle(z)==2,"word");
 T=15;
 while(true){
   B rem=T-t;
   bool last=rem.approx()<tr.scale()*1.04;
   B step=last?rem:B::dbl(tr.scale());
   test(step.positive()&&tr.chain.steps<5000,"padding");
   State prior=tr.range(),guard;
   tube(guard,prior,(step/2).extra(step/2));
   tr.step(step);
   segment(prior,tr.range(),guard,step,false,0);
   t=t+step;
   if(last) break;
 }
 cout<<word<<" nodes "<<nodes<<" through 15"<<endl;
 test(word=="21231232321","extended word");
 for(int i=0;i<1100;i++){
   B step=B::dbl(tr.scale());tr.step(step);t=t+step;
   B u=sum_inverse(tr.range());
   if(5<u){
     test(t<16,"late escape");
     cout<<"continued t "<<t.show(12)<<" U "<<u.show(12)<<"\n";return;
   }
 }
 test(false,"missing exit");
}
}
int main(){
 try{
   test(fegetround()==FE_TONEAREST,"rounding");
   bits=240;degree=44;variational=28;fraction=.035;
   branch(-1);branch(1);branch(0);
   cout<<"PASS continuous family. Cost < 999/2000 then > 3/5. I'=0 at an intermediate parameter.\n";
 }catch(const exception& e){cerr<<e.what()<<"\n";return 1;}
}
