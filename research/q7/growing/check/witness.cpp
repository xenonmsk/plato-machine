// Three consecutive switch angles in the most cancellation-sensitive row of Growing.
// Standalone specialization of the Plato machine finite verifier in Times. Requires FLINT 3.
// Only directed ball comparisons decide acceptance. Decimal approximations
// are display values. The scaled angles below are exact decimal interval inputs.
#include <flint/arb.h>
#include <array>
#include <algorithm>
#include <string>
#include <iostream>
#include <stdexcept>
#include <utility>
#ifndef SPLIT_PREC
#define SPLIT_PREC 288
#endif
#ifndef SPLIT_DEGREE
#define SPLIT_DEGREE 56
#endif
static constexpr int prec=SPLIT_PREC, N=SPLIT_DEGREE;
static int it;
static bool midpoint;
static void check(bool a,const char* msg){if(!a)throw std::runtime_error(msg);}
struct B{
    arb_t a;
    B(){arb_init(a);}
    B(long x):B(){arb_set_si(a,x);}
    B(const B&x):B(){arb_set(a,x.a);}
    B& operator=(const B&x){if(this!=&x)arb_set(a,x.a);return *this;}
    ~B(){arb_clear(a);}
    static B parse(const char* s){B z;check(!arb_set_str(z.a,s,prec),"parse");return z;}
    std::string show(int n=19)const{char*p=arb_get_str(a,n,0);std::string t(p);flint_free(p);return t;}
    B mid()const{B z;arb_get_mid_arb(z.a,a);return z;}
    bool has(const B&b)const{return arb_contains_interior(a,b.a);}
    int sign()const{return arb_is_positive(a)?1:(arb_is_negative(a)?-1:0);}
    B operator-()const{B z;arb_neg(z.a,a);return z;}
    friend B operator+(const B&x,const B&y){B r;arb_add(r.a,x.a,y.a,prec);return r;}
    friend B operator-(const B&x,const B&y){B r;arb_sub(r.a,x.a,y.a,prec);return r;}
    friend B operator*(const B&x,const B&y){B r;arb_mul(r.a,x.a,y.a,prec);return r;}
    friend B operator/(const B&x,const B&y){B r;arb_div(r.a,x.a,y.a,prec);return r;}
};
static bool above(const B&x,const B&y){return arb_gt(x.a,y.a);}
static B sqrtb(const B&x){check(x.sign()>0,"sqrt");B r;arb_sqrt(r.a,x.a,prec);return r;}
static B sqr(const B&x){B r;arb_sqr(r.a,x.a,prec);return r;}
static B join(const B&x,const B&y){B r;arb_union(r.a,x.a,y.a,prec);return r;}
static B cut(const B&x,const B&y){B r;check(arb_intersection(r.a,x.a,y.a,prec),"empty Newton step");return r;}
static B PI(){B p;arb_const_pi(p.a,prec);return p;}
using State=std::array<B,9>; // z, z', R, Rdot (physical), E
static B alpha=B(255)/512,beta=B(257)/512;
struct Jet{
    arb_ptr v;
    Jet():v(_arb_vec_init(N+1)){}
    Jet(const Jet&)=delete;
    ~Jet(){_arb_vec_clear(v,N+1);}
    void put(int i,const B&x){arb_set(v+i,x.a);}
    B operator[](int i)const{B x;arb_set(x.a,v+i);return x;}
    B mul(const Jet&y,int n,int skip=0)const{
        B r;arb_dot(r.a,nullptr,0,v+skip,1,y.v+n-skip,-1,n+1-skip,prec);return r;
    }
    B eval(const B&t,int n=N)const{
        B x=(*this)[n];
        for(int i=n-1;i>=0;i--){arb_mul(x.a,x.a,t.a,prec);arb_add(x.a,x.a,v+i,prec);}
        return x;
    }
    void inv3(Jet&w,int n){ // coefficient of w^(-3/2)
        if(!n){put(0,1/(w[0]*sqrtb(w[0])));return;}
        B q,r;
        for(int k=1;k<=n;k++){
            arb_mul_si(q.a,w.v+k,2*n+k,prec);
            arb_submul(r.a,q.a,v+n-k,prec);
        }
        put(n,r/(2*n*w[0]));
    }
};
struct J {
    Jet state[9],rad,xx,xy,pl[2],mi[2],p2,m2,p3,m3,fx,fy,cx,cy,velx,vely,ax,ay;
    void init(const State&x){for(int i=0;i<9;i++)state[i].put(0,x[i]);}
    // M=2, m3=2, C=4, c=1. The two components of z' are state[2:4].
    void gen(int n){
        Jet &x=state[0],&y=state[1],&u=state[2],&v=state[3],&E=state[8];
        B X=x.mul(x,n),Y=y.mul(y,n);
        rad.put(n,X+Y); xx.put(n,X-Y); xy.put(n,2*x.mul(y,n));
        for(int i=0;i<2;i++){
            B g=i?xy[n]:xx[n];
            pl[i].put(n,state[4+i][n]+alpha*g);
            mi[i].put(n,state[4+i][n]-beta*g);
        }
        p2.put(n,pl[0].mul(pl[0],n)+pl[1].mul(pl[1],n));
        m2.put(n,mi[0].mul(mi[0],n)+mi[1].mul(mi[1],n));
        p3.inv3(p2,n);m3.inv3(m2,n);
        B px=pl[0].mul(p3,n),py=pl[1].mul(p3,n);
        B mx=mi[0].mul(m3,n),my=mi[1].mul(m3,n);
        fx.put(n,2*(mx-px));fy.put(n,2*(my-py));
        ax.put(n,-4*(beta*px+alpha*mx));ay.put(n,-4*(beta*py+alpha*my));
        cx.put(n,x.mul(fx,n)+y.mul(fy,n));cy.put(n,x.mul(fy,n)-y.mul(fx,n));
        velx.put(n,x.mul(u,n)-y.mul(v,n));vely.put(n,x.mul(v,n)+y.mul(u,n));
        x.put(n+1,u[n]/(n+1));y.put(n+1,v[n]/(n+1));
        u.put(n+1,(E.mul(x,n)+rad.mul(cx,n))/(2*n+2));
        v.put(n+1,(E.mul(y,n)+rad.mul(cy,n))/(2*n+2));
        state[4].put(n+1,rad.mul(state[6],n)/(n+1));
        state[5].put(n+1,rad.mul(state[7],n)/(n+1));
        state[6].put(n+1,rad.mul(ax,n)/(n+1));
        state[7].put(n+1,rad.mul(ay,n)/(n+1));
        E.put(n+1,2*(velx.mul(fx,n)+vely.mul(fy,n))/(n+1));
    }
    State eval(const B&t)const{
        State y;for(int i=0;i<9;i++)y[i]=state[i].eval(t);return y;
    }
    B elapsed(const B&t)const{
        B q;
        for(int j=N-1;j>=0;j--)q=(q+rad[j]/(j+1))*t;
        return q;
    }
};
struct Axes{B X,Y,dX,dY,S;};
static Axes axes(const State&s){
    B x=s[0],y=s[1],u=s[2],v=s[3];
    B r=s[4],h=s[5],L=sqrtb(sqr(r)+sqr(h));
    B speed=sqr(x)+sqr(y),r1=speed*s[6],h1=speed*s[7];
    B A=L+r,A1=(r*r1+h*h1)/L+r1;
    check(h.sign()>0,"upper half-plane");
    return { A*x+h*y,A*y-h*x,
             A*u+h*v+A1*x+h1*y,A*v-h*u+A1*y-h1*x,2*L*A };
}
static B root(const J&f,const B&H,int which){
    B I=join(0,H);
    for(int j=0;j<10;j++){
        auto m=I.mid();
        check(above(m,0)&&above(H,m),"interval Newton midpoint outside step");
        Axes y=axes(f.eval(m)),t=axes(f.eval(I));
        B d=which?t.dY:t.dX;check(d.sign()!=0,"Newton derivative");
        I=cut(I,m-(which?y.Y:y.X)/d);
    }
    check(above(I,0)&&above(H,I),"interval Newton bracket outside step");
    return I;
}
static B pow2(int e){B z=1;arb_mul_2exp_si(z.a,z.a,e);return z;}
static std::array<B,3> times,distances;
static B distance_deriv(const State&s){return 2*(s[0]*s[2]+s[1]*s[3]);}
static std::string check_window(const J&f,const B&H,const B&T0,int n){
    B X=root(f,H,0),Y=root(f,H,1),r=X-Y;
    check(r.sign()!=0,"binary or unresolved order");
    B s=r.sign()>0?r:-r;
    auto tube=axes(f.eval(join(X,Y)));
    B p=sqr(tube.dX),q=sqr(tube.dY),Z=tube.S;
    check(p.sign()&&q.sign()&&Z.sign()>0,"slope");
    B G=sqr(s)*s*(p+q)/(3*Z);
    B d=sqr(s)*p*q/(Z*(p+q));
    // Certify that the distance minimum lies between the roots, also in the entire window.
    auto l=f.eval(r.sign()>0?Y:X),u=f.eval(r.sign()>0?X:Y);
    check(distance_deriv(l).sign()<0&&distance_deriv(u).sign()>0,"distance bracket");
    check(above(pow2(-20),d),"distance too large");
    times[n-1]=G;distances[n-1]=d;
    B Tx=T0+f.elapsed(X),Ty=T0+f.elapsed(Y);
    check(G.sign()>0&&d.sign()>0,"nonpositive time or distance");
    std::string order=r.sign()>0?"21":"12";
    bool direct=arb_overlaps(Tx.a,Ty.a);
    if(!direct){
        B raw=r.sign()>0?Tx-Ty:Ty-Tx;
        check(arb_overlaps(raw.a,G.a),"inconsistent clocks");
    }
    if(midpoint)std::cout<<"window "<<n<<" order "<<order<<" G "<<G.show(14)<<" d "<<d.show(14)<<"\n";
    else std::cout<<n<<"="<<order<<(n<3?" ":"");
    return order;
}
static std::string launch(const B&angle,int grid){
    B A=96;int k=2;
    check(k>=1&&k<5000&&grid>=21&&grid<=200&&grid%2==1,"settings");
    B h=PI()/grid, interval=join(0,h),elapsed;
    State y;B t=angle/2;arb_sin_cos(y[1].a,y[0].a,t.a,prec);y[5]=A;y[8]=-2;
    J jet,box;
    std::string word;
    int hits=0;
    for(it=0;it<grid*(k+1);it++){
        State b=y;
        for(int j=0;j<9;j++){
            B e=h*(j<4?3:(j<6?2:1));
            arb_add_error(b[j].a,e.a);
        }
        box.init(b);box.gen(0);
        for(int j=0;j<9;j++)check(b[j].has(y[j]+interval*box.state[j][1]),"Picard inclusion");
        jet.init(y);
        for(int j=0;j<N-1;j++){
            if(j)box.gen(j);
            jet.gen(j);
        }
        box.gen(N-1);
        for(int j=0;j<9;j++)jet.state[j].put(N,box.state[j][N]);
        jet.rad.put(N-1,box.rad[N-1]);
        State cells=jet.eval(interval);
        Axes inside=axes(cells);
        check(above(sqr(cells[4])+sqr(cells[5]),B(4)*sqr(sqr(cells[0])+sqr(cells[1]))),"outer clearance");
        if(!inside.X.sign()||!inside.Y.sign()){
            auto z=jet.eval(h);
            auto a0=axes(y),a1=axes(z);
            check(a0.X.sign()*a1.X.sign()==-1&&a0.Y.sign()*a1.Y.sign()==-1,"root isolation");
            check(inside.dX.sign()&&inside.dY.sign(),"simple roots");
            B cv=sqr(cells[2])+sqr(cells[3])+cells[0]*box.state[2][1]+cells[1]*box.state[3][1];
            check(above(cv,0),"minimum not convex");
            hits++;
            word+=check_window(jet,h,elapsed,1+it/grid);
        }else check(above(cells[0],pow2(-10))||above(-cells[0],pow2(-10)),"off-step distance");
        elapsed=elapsed+jet.elapsed(h);
        y=jet.eval(h);
        if((it+1)%grid==0){check(hits==1,"window count");hits=0;}
    }
    if(!midpoint)std::cout<<"\n";
    return word;
}

static B radial_time(const B&w){
    B a;arb_atan(a.a,w.a,prec);return (a+w/(1+sqr(w)))/sqrtb(8);
}
static std::pair<B,B> values(const B&u){
    B lo=0,hi=1;
    check(above(u,0)&&above(radial_time(hi),u),"radial bracket");
    for(int i=0;i<174;++i){
        B m=(lo+hi)/2,z=radial_time(m)-u;
        check(z.sign()!=0,"ambiguous radial inversion");
        if(z.sign()>0)hi=m;else lo=m;
    }
    B w=join(lo,hi),x=sqr(w),p=1+x/3;
    return {2*w*p/sqrtb(8),(x/3+sqr(x)/5)/p};
}
static void verify(int grid){
    B radius=B::parse("1e-25");
    std::array<B,3>a{
        B::parse("0.43749892855006132449478243699161"),
        B::parse("0.43750055535255788764779463367769"),
        B::parse("0.43750380913176661994252380788433")};
    B Q=B(7)/16,sw=B(1)/(96*256),lambda=B(1)/(96*sqrtb(96));
    std::array<B,3> U,P;
    std::cout<<"subdivision "<<grid<<" degree "<<N<<" precision "<<prec<<"\n";
    for(int i=0;i<3;i++){
        B u=(2*i+1)*PI()*lambda/4;
        auto r=values(u);U[i]=r.first;P[i]=r.second;
        std::cout<<i+1<<" lower: ";
        auto low=launch((a[i]-radius)*sw,grid);
        std::cout<<i+1<<" upper: ";
        auto high=launch((a[i]+radius)*sw,grid);
        check(low.substr(2*i,2)=="12"&&high.substr(2*i,2)=="21","switch bracket");
        arb_add_error(a[i].a,radius.a);
    }
    midpoint=true;
    auto mid=launch((a[0]+a[1])*sw/2,grid);
    check(mid=="211212","midpoint order");
    B d=a[1]-a[0],e=a[2]-a[1];
    check(above(d,0)&&above(e,d),"spacing and convexity");
    B x=d/(Q*(P[1]-P[0])),y=(e-d)/(Q*((P[2]-P[1])-(P[1]-P[0])));
    auto inside=[](const B&x,const char*lo,const char*hi){
        check(above(x,B::parse(lo)) && above(B::parse(hi),x),"ratio bracket");
    };
    inside(x,"0.99995922607","0.99995922608");
    inside(y,"0.99995921894","0.99995921895");
    std::cout<<"spacing "<<x.show(16)<<" curvature "<<y.show(16)<<"\n";
    for(int i=0;i<2;i++){
        B D=(B(15)/4)*sw*lambda*U[i]*d/2;
        B eta=4*distances[i]/sqr(D),theta=3*times[i]/(sqr(D)*D);
        std::cout<<"ratios "<<i+1<<" distance "<<eta.show(14)<<" time "<<theta.show(14)<<"\n";
        inside(eta,"0.99989198","0.99989200");
        inside(theta,"0.99983798","0.99983800");
    }
}
int main(int argc,char**argv){
    try{check(argc==2,"grid");verify(std::stoi(argv[1]));std::cout<<"passed\n";}
    catch(const std::exception& e){std::cerr<<"inconclusive step "<<it<<": "<<e.what()<<"\n";return 1;}
}
