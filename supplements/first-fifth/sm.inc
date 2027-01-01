// Static entrance guard on a collinear syzygy.
// s is the shorter adjacent length divided by R = sqrt(I).
I sshort(I t){return ((1+S)/2)*(t+2-S)/rt(1+sq(t));}
I plimit(I t){return Q(85,100)+5*t;}
long long rtests=0;int rmax=0;
bool reach(I t,I radius,int depth=0){
  rtests++;rmax=max(depth,rmax);
  I s=hull(sshort(t.lo()),sshort(t.hi())),d=rt(Q(3,2)-3*sq(s)/4);
  I a=radius*s,r=radius*d;
  I f=1/s+1/(d+s/2)+1/(d-s/2);
  if(f>H*radius)return true;
  I vv=2*(B-radius)*(radius+B-3)/sq(radius);
  I kin=2*(f/radius-1), P=plimit(t);
  I h=1/(H-2/(B*rt(Q(3,2))));
  if(a<h)return true;
  I speed=rt(mx(0,(2-sq(s))*(kin-vv)*sq(P)/(1+sq(P))))-s*rt(mx(0,vv));
  I b=a*rt(mx(0,(2-sq(s))*kin/(1+sq(P))));
  I vr=mx(0,3*(radius*rt(mx(0,vv))-speed*a/2)/(2*r));
  if(speed.lo()>0){
    for(int k: {60,40,80,30,20,90,10}){
      I c=(Q(k,100)*speed).lo();
      if(!(c>0))continue;
      I T=(a.hi()-h)/c;
      for(int fr : {93,86,75}){
        I l=(r*Q(fr,100)).lo();
        if(!(l>a.hi()/2))continue;
        I den=sq(sq(l)-sq(a.hi())/4);
        I acc=3*(sq(l)+sq(a.hi())/4)/den;
        if(!(r.lo()-vr.hi()*T-acc*sq(T)/2>l))continue;
        I C=l/den;
        if(!(4*C*cube(a.hi())<1))continue;
        I b1=b+C*(cube(a.hi())-cube(h))/(2*c);
        I chk=sq(speed)-sq(b1)*(1/sq(h)-1/sq(a))+4*(1/h-1/a)-2*C*(sq(a)-sq(h));
        if(chk>sq(c)) return true;
      }
    }
  }
  if(depth>29){
   printf("fail t %.8f R %.7f a%.4g q%.3g speed%.3g b %.4g\n",t.f(),radius.f(),a.f(),P.f(),speed.f(),b.f());return false;
  }
  if((t.h-t.l)*12>radius.h-radius.l){
    Z m=(t.l+t.h)/2;
    return reach({t.l,m},radius,depth+1)&&reach({m,t.h},radius,depth+1);
  }
  Z m=(radius.l+radius.h)/2;
  return reach(t,{radius.l,m},depth+1)&&reach(t,{m,radius.h},depth+1);
}
