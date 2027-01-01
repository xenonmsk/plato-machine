// Validated segments. Uses archived Cartesian jets, a fresh shooting layout.
#define main archived_main
#include "arc.cpp"
#undef main
void emit(const char* label,const State &row){
 cout<<label;
 for(auto &x:row)cout<<" "<<x.dump();
 cout<<endl;
}
State start0(B a,B b,B u,B v,B c){
 auto y=launch(false,a,b,c);
 y[4]=2*u+v;y[6]=u+2*v;
 return y;
}
int main(int argc,char **argv){
 try {
  test(argc==13 && fegetround()==FE_TONEAREST,"arguments or rounding mode");
  bits=224;degree=42;variational=22;fraction=.073;
  if(stoi(argv[11])>0){bits=256;degree=52;variational=28;fraction=.047;}
  B a=B::parse(argv[1]), b=B::parse(argv[2]), u=B::parse(argv[3]),v=B::parse(argv[4]),c=B::parse(argv[5]),t=B::parse(argv[6]);
  const int N=stoi(argv[7]),d=stoi(argv[8]),p=stoi(argv[9]),q=stoi(argv[10]);
  test(N>1 && d>=35 && p>=40 && q>=35,"profile");
  char mode=argv[12][0];test(mode=='F'||mode=='T'||mode=='R',"mode");
  B rad=B::pow2(-d),seed=B::pow2(-p),time=B::pow2(-q);
  State centre=start0(a,b,u,v,c), first=start0(a,b.extra(seed),u.extra(seed),v.extra(seed),c.extra(seed)),ext;
  for(int j=0;j<8;j++)ext[j]=(first[j]-centre[j]).upperabs();
  int mid=middle(first),target=mode=='T' && mid<3?3-mid:mid;
  string word=to_string(mid);int dir=sign(rate(first));int lastdir=mode=='T'?dir:-dir;
  test(dir!=0,"initial label");
  B h0=B::pow2(-15);
  for(int k=0;k<N;k++){
    bool end=k+1==N;
    Trajectory tr(centre,ext);
    B left=t/(2*N)-(end?h0:B(0));
    while(true){
      double guess=tr.scale();test(guess>1e-10 && tr.chain.steps<12000,"step guard");
      bool last=left.approx()<guess*1.07;
      B h=last?left:B::dbl(guess);
      test(h.positive(),"time");
      State st=tr.range(),box;
      tube(box,st,(h/2).extra(h/2));
      tr.step(h);
      auto at=tr.range();
      int l=sign(alpha(st)),r=sign(alpha(at));
      test(r && ((k==0 && tr.chain.steps==1) || l),"endpoint");
      if(!sign(alpha(box))){
        test(sign(rate(box))!=0,"tangency");
        if(l && r!=l){test(sign(rate(box))==r,"sign");word+=char('0'+middle(box));}
      }else test(l==r,"events");
      if(last) break;
      left=left-h;
    }
    B padding;
    if(end){
      State last;
      tube(last,tr.range(),(h0/2).extra(h0/2+time));
      if(mode=='R')lastdir=sign(rate(last));
      test(lastdir && sign(rate(last))==lastdir && sign(alpha(tr.range()))==-lastdir,"last slope");
      test(middle(last)==target,"last label");
      tr.step(h0);
      State y;auto g=tube(y,tr.range(),B(0).extra(time));
      padding=time*maximum(B(1),norm(g.g));
      test(2*padding<B(1),"tangent bound");
      emit("end",y);emit("field",g.f);
    }
    cout<<"segment "<<k<<" "<<tr.chain.steps<<endl;
    emit("start",centre);
    emit("point",tr.point());
    for(int i=0;i<8;i++){
      State column; B size;
      for(int j=0;j<8;j++){
        column[j]=tr.accumulated.get(j,i);
        size=maximum(size,column[j].upperabs());
      }
      for(B &x:column)x=x.extra(2*padding*size);
      emit("col",column);
    }
    centre=tr.point();
    for(int i=0;i<8;i++){centre[i]=centre[i].mid();ext[i]=rad;}
  }
  cout<<"word "<<word<<endl;
  return 0;
 }catch(const exception &e){cerr<<e.what()<<endl;return 1;}
}
