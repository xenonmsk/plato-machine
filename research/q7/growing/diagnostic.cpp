// Binary collision curves on the time scale of the outer fall.
// Optional floating-point diagnostic. This is not a rigorous enclosure.
// Units: M=m3=1, gamma=(m1-m2)/M, epsilon=gamma*scaled/A.
// No archive or manuscript data are needed. Avoid subtracting absolute
// physical times, which would lose the neighbouring syzygy gaps.
// Build with a standard C++17 compiler, -ffp-contract=off -fno-fast-math.
#ifdef NDEBUG
#error Keep assertions enabled.
#endif
#ifdef __FAST_MATH__
#error This diagnostic requires ordinary floating-point semantics.
#endif
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <complex>
#include <algorithm>
using P=std::complex<double>;
const double pi=std::acos(-1.), c=std::sqrt(.5), h=pi/(2*c), tau=h/2, Q=7./16;
struct V {
    P z,p,R,w;
    V operator+(V b)const{return {z+b.z,p+b.p,R+b.R,w+b.w};}
    V operator-(V b)const{return {z-b.z,p-b.p,R-b.R,w-b.w};}
    V operator*(double k)const{return {z*k,p*k,R*k,w*k};}
};
struct Run {
    double A,g,a,b,e0,dt;
    Run(double A,double g,int n):A(A),g(g),a((1-g)/2),b((1+g)/2),dt(h/n){}
    double E(P R,P x) const {return 1/(a*abs(R+a*x))+1/(b*abs(R-b*x));}
    // Eliminate inner energy by conservation of total Jacobi energy.
    // The reduced masses are a*b and 1/2.
    V vf(const V&v)const{
        auto z=v.z,x=z*z;
        P left=v.R+a*x,right=v.R-b*x;
        double l=abs(left),r=abs(right),z2=norm(z);
        P l3=left/(l*l*l),r3=right/(r*r*r);
        double e=e0+1/(a*l)+1/(b*r)-norm(v.w)/(4*a*b);
        return {v.p,(e*z+z2*conj(z)*(r3-l3))*.5,z2*v.w,(-2*z2)*(b*l3+a*r3)};
    }
    // Modified midpoint extrapolated through orders 2, 4, 6 and 8.
    V step(V y,double H)const{
        V t[4];
        auto f=vf(y);
        for(int i=0;i<4;i++){
            int n=2*(i+1);double delta=H/n;
            V u=y,v=y+f*delta;
            for(int j=1;j<n;j++){V w=u+vf(v)*(2*delta);u=v;v=w;}
            t[i]=(u+v+vf(v)*delta)*.5;
            for(int j=i-1;j>=0;j--){
                double ratio=double(i+1)/(j+1);
                t[j]=t[j+1]+(t[j+1]-t[j])*(1/(ratio*ratio-1));
            }
        }
        return t[0];
    }
    // At an exact binary both Cartesian components vanish.
    // First solve Re(z)=0 by regular-time Newton iteration around S_k.
    V event(int k,double scaled){
        V v{std::polar(1.,scaled*g/(2*A)),{},P(0,A),{}};
        e0=-1-E(v.R,v.z*v.z);
        for(int i=0;i<(2*k-1)*int(std::lround(h/dt));i++)v=step(v,dt);
        for(int i=0;i<4;i++)v=step(v,-v.z.real()/v.p.real());
        assert(std::abs(v.z.real())<1e-20);
        return v;
    }
    double discrepancy(int k,double a0){return event(k,a0).z.imag();}
    // Now solve Im(z)=0 in the scaled angle by a fixed secant slope.
    // No torque integration or previously fitted collision angles.
    double root(int k){
        double x=Q;
        double slope=(discrepancy(k,x+.1)-discrepancy(k,x-.1))/.2;
        for(int i=0;i<4;i++)x-=discrepancy(k,x)/slope;
        return x;
    }
    // Local time displacements from the Re(z) root. The three choices
    // locate the two rotated component roots and the minimum of |z|^2.
    double offset(V ref, int component){
        double d=0;
        for(int i=0;i<4;i++){
            V x=step(ref,d);
            P phase=std::polar(1.,-std::arg(x.R)/2);
            P f=phase*x.z, df=phase*(x.p-P(0,norm(x.z)*imag(x.w/x.R)/2.)*x.z);
            if(component==0)d-=f.real()/df.real();
            if(component==1)d-=f.imag()/df.imag();
            if(component==2)d-=real(conj(x.z)*x.p)/(norm(x.p)+real(conj(x.z)*vf(x).p));
        }
        return d;
    }
    std::array<double,2> pair(int k,double value,bool word21){
        V ref=event(k,value);
        double x=offset(ref,0),y=offset(ref,1),z=offset(ref,2);
        assert((x>y)==word21);
        assert((z-x)*(z-y)<0);
        double minr=norm(step(ref,z).z);
        double time=std::abs(x-y)/6*(norm(step(ref,x).z)+4*norm(step(ref,(x+y)/2).z)+norm(step(ref,y).z));
        return {minr,time};
    }
};
struct Radial {
    double U,Pf;
    explicit Radial(double u){
        double theta=u;
        for(int i=0;i<6;i++)theta-=(theta+sin(theta)*cos(theta)-2*u)/(2*cos(theta)*cos(theta));
        double w=tan(theta),w2=w*w;
        U=w*(1+w2/3);
        Pf=(1+w2*(2./3+w2/5))/(1+w2/3);
    }
};
struct Output{
    double gap, curvature, d0,d1, t0,t1;
};
Output measure(double A,double g,int k,int n){
    Run m(A,g,n);
    double lambda=pow(A,-1.5),d=1/A;
    Radial x((2*k-1)*tau*lambda),y((2*k+1)*tau*lambda);
    double ak=m.root(k),bk=m.root(k+1),a=(ak+bk)/2;
    double ck=m.root(k+2);
    Radial y2((2*k+3)*tau*lambda);
    assert(ak<bk && ck-bk>bk-ak);
    double ratio=((ck-bk)-(bk-ak))/(Q*((y2.Pf-y.Pf)-(y.Pf-x.Pf)));
    auto l=m.pair(k,a,true),r=m.pair(k+1,a,false);
    double dl=6*(5./16)*g*d*lambda*x.U*(bk-ak)/2;
    double dr=dl*(y.U/x.U);
    return {(bk-ak)/(Q*(y.Pf-x.Pf)),ratio,l[0]*(4*c*c)/(dl*dl),r[0]*(4*c*c)/(dr*dr),
           l[1]*3*pow(c,4)/pow(dl,3),r[1]*3*pow(c,4)/pow(dr,3)};
}
int main(){
    std::puts("A gamma k spacing curvature min-k min-next gap-k gap-next mesh-change");
    for(double A : {12.,24.,48.,96.}){
        for(double g : {.5,.03125,.00390625}){
            for(int k : {1,int(.14*pow(A,1.5))}){
                auto a=measure(A,g,k,24), b=measure(A,g,k,48);
                auto diff=std::max({fabs(a.gap-b.gap), fabs(a.curvature-b.curvature),
                                    fabs(a.d0-b.d0), fabs(a.d1-b.d1),
                                    fabs(a.t0-b.t0), fabs(a.t1-b.t1)});
                for(double v : {b.gap,b.curvature,b.d0,b.d1,b.t0,b.t1})
                    assert(std::isfinite(v) && v>.9 && v<1.1);
                assert(diff<.02);
                std::printf("%.0f %.8f %3d %.9f %.9f %.9f %.9f %.9f %.9f %.3g\n",
                    A,g,k,b.gap,b.curvature,b.d0,b.d1,b.t0,b.t1,diff);
                std::fflush(stdout);
            }
        }
    }
}
