// Numerical shooting in relative coordinates. All decisions need a separate
// interval check. Neither trajectory truncation nor rounding is validated here.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace {
using namespace std;
void ensure(bool v,const char* reason){
    if(!v) throw runtime_error(reason);
}

#ifdef FRACTION
constexpr int P=FRACTION, M=WIDTH;
using X=_BitInt(M);
using W=_BitInt(2*M);
using U=unsigned _BitInt(M);
// Modulo products are used only in the numerical stage. Check the
// range of their operands at the end of each polynomial coefficient.
struct Scalar{
    X z;
    Scalar(): z(0) {}
    static Scalar from(X z){Scalar t;t.z=z;return t;}
    Scalar(double d) {
        ensure(isfinite(d) && abs(d)<ldexp(1., M-P-3), "scalar range");
        int exp=0;
        auto m=(int64_t)ldexp(frexp(d,&exp),53);
        exp+=P-53;
        z=exp>=0?X(U(m)<<exp):exp<=-54?X(0):(X(m)>>(-exp));
    }
    explicit operator double() const {
        // Typical values need only the leading three limbs.
        U a=z<0?U(0)-U(z):U(z);
        double t=ldexp(double(uint64_t(a>>(M-64))),M-64-P);
        for(int i=M-128;i>=0;i-=64)t+=ldexp(double(uint64_t(a>>i)),i-P);
        return z<0?-t:t;
    }
    Scalar operator+(Scalar b)const{return from(X(U(z)+U(b.z)));}
    Scalar operator-(Scalar b)const{return from(X(U(z)-U(b.z)));}
    Scalar operator-()const{return from(X(U(0)-U(z)));}
    Scalar operator*(Scalar b)const{return from(X((W(z)*b.z)>>P));}
    Scalar operator*(int b)const{return from(X(U(z)*b));}
    bool operator<(Scalar b)const{return z<b.z;}
};
Scalar input(){
    string s;
    cin>>s;
    ensure(s.size()>=2 && s.size()<=(M+3)/4+1 && (s[0]=='+'||s[0]=='-'),"hex input");
    U t=0;
    for(size_t i=1;i<s.size();i++){
        unsigned d=s[i]>='a'? s[i]-'a'+10:s[i]-'0';
        ensure(d<16, "hex input");
        t=(t<<4)|d;
    }
    ensure((t>>(M-4))==0,"input range");
    return Scalar::from(s[0]=='-'?-X(t):X(t));
}
void output(Scalar x) {
    U a=x.z<0?U(0)-U(x.z):U(x.z);
    cout<<(x.z<0?" -":" +");
    for(int i=M-4;i>=0;i-=4)cout<<"0123456789abcdef"[int((a>>i)&15)];
}
Scalar inv(Scalar x){
    Scalar y(1./double(x));
    for(int i=48;i<=P;i*=2)y=y*(Scalar(2.)-x*y);
    return y;
}
Scalar rsqrt(Scalar x){
    Scalar y(1./sqrt(double(x)));
    for(int i=48;i<=P;i*=2)y=y*((Scalar(3.)-x*y*y)*Scalar(.5));
    return y;
}
void range(Scalar x){
    auto high=x.z>>(M-6);
    ensure(high==0 || high==-1,"fixed-point range");
}
#else
using Scalar=double;
Scalar input(){Scalar s=0;cin>>s;return s;}
void output(Scalar s){cout<<" "<<s;}
Scalar inv(Scalar x){return 1./x;}
Scalar rsqrt(Scalar x){return 1./sqrt(x);}
void range(Scalar x){ensure(isfinite(x),"binary64 overflow");}
#endif

template<int K> struct Jet{
    Scalar v[K]{};
    Jet()=default;
    Jet(Scalar x){v[0]=x;}
    Jet operator+(const Jet& y)const{
        Jet z;
        for(int i=0;i<K;i++)z.v[i]=v[i]+y.v[i];
        return z;
    }
    Jet operator-(const Jet& y)const{
        Jet z;
        for(int i=0;i<K;i++)z.v[i]=v[i]-y.v[i];
        return z;
    }
    Jet operator-()const{
        Jet z;
        for(int i=0;i<K;i++)z.v[i]=-v[i];
        return z;
    }
    Jet operator*(const Jet& y)const{
        Jet z(v[0]*y.v[0]);
        for(int i=1;i<K;i++)z.v[i]=v[0]*y.v[i]+v[i]*y.v[0];
        return z;
    }
    Jet operator*(Scalar x)const{
        Jet z;
        for(int i=0;i<K;i++)z.v[i]=v[i]*x;
        return z;
    }
    Jet operator*(int n)const{
        Jet z;
        for(int i=0;i<K;i++)z.v[i]=v[i]*n;
        return z;
    }
    void check() const {for(auto x:v)range(x);}
};

constexpr int N=ORDER;
template<int K> using Vector8=array<Jet<K>,8>;
using Mass=array<Scalar,3>;
double delta(const double *z,int i,int j){return i==2?z[j]-z[j+2]:z[2*i+j];}

template<int K> struct Series{
    using J=Jet<K>;
    using V=Vector8<K>;
    struct Pair{
        array<J,N> x,y,d,b;
        J recip;
        Scalar inv_scale;
    };
    Pair pairs[3];
    J q[N+2][4],v[N+1][4];
    array<Scalar,2*N+1> div;
    Series(){for(int k=1;k<=2*N;k++) div[k]=inv(Scalar(double(k)));}
    void force(int i,int n,J* f){
        auto& p=pairs[i];
        auto& x=p.x; auto& y=p.y; auto& d=p.d; auto& b=p.b;
        for(int j=0;j<2;j++){
            J diff=i==2?q[n][j]-q[n][j+2]:q[n][2*i+j];
            (j?y:x)[n]=diff*p.inv_scale;
        }
        J s;
        for(int k=0;2*k<n;k++)s=s+x[k]*x[n-k]+y[k]*y[n-k];
        s=s*2;
        if(!(n%2)) s=s+x[n/2]*x[n/2]+y[n/2]*y[n/2];
        d[n]=s;
        if(n==0){
            Scalar r=inv(s.v[0]);
            p.recip=J(r);
            b[0]=J(r*rsqrt(s.v[0]));
            for(int j=1;j<K;j++){
                auto rel=s.v[j]*r;
                p.recip.v[j]=-(rel*r);
                b[0].v[j]=(rel*b[0].v[0])*Scalar(-1.5);
            }
        }else{
            J sum;
            for(int k=1;k<=n;k++)sum=sum+(d[k]*b[n-k])*(-2*n-k);
            b[n]=(sum*div[2*n])*p.recip;
        }
        b[n].check();
        for(int j=0;j<2;j++){
            const auto& yj=j?y:x;
            J t;
            for(int k=0;k<=n;k++)t=t+yj[k]*b[n-k];
            f[j]=t;
        }
    }
    V next(const V& state,Scalar h,const Mass& m,const array<double,3>& scale){
        V out=state;
        Scalar factor[3];
        for(int j=0;j<3;j++){
            auto u=pairs[j].inv_scale=Scalar(scale[j]);
            factor[j]=(h*u)*u;
        }
        for(int j=0;j<4;j++){
            q[0][j]=state[j];
            v[0][j]=state[j+4];
            q[1][j]=v[0][j]*h;
        }
        for(int n=0;n<N;n++){
            J f[3][2];
            for(int i=0;i<3;i++){
                force(i,n,f[i]);
                for(int j=0;j<2;j++)f[i][j]=f[i][j]*factor[i];
            }
            for(int j=0;j<4;j++){
                int k=j%2;
                J impulse= j<2? -(f[0][k]*(m[0]+m[2]))-(f[1][k]+f[2][k])*m[1]:
                                  -(f[1][k]*(m[1]+m[2]))-(f[0][k]-f[2][k])*m[0];
                v[n+1][j]=impulse*div[n+1];
                q[n+2][j]=(v[n+1][j]*h)*div[n+2];
                out[j]=out[j]+q[n+1][j];
                out[j+4]=out[j+4]+v[n+1][j];
            }
        }
        for(const auto& z:out)z.check();
        return out;
    }
    V at(Scalar t)const{
        V s;
        for(int j=0;j<4;j++){
            auto x=q[N][j],y=v[N][j];
            for(int n=N-1;n>=0;n--){
                x=q[n][j]+x*t;
                y=v[n][j]+y*t;
            }
            s[j]=x;s[j+4]=y;
        }
        return s;
    }
};

template<int K> array<double,8> values(const Vector8<K>& s){
    array<double,8> z;
    for(int k=0;k<8;k++)z[k]=double(s[k].v[0]);
    return z;
}
template<int K> Scalar observed(const Vector8<K>& s,const Mass& m,bool area){
    auto x=[&](int j){return s[j].v[0];};
    if(area) return x(0)*x(3)-x(1)*x(2);
    Scalar D(0.);
    for(int j=0;j<2;j++){
        D=D+x(j)*x(j+4)*m[0]*m[2]+x(j+2)*x(j+6)*m[1]*m[2]+(x(j)-x(j+2))*(x(j+4)-x(j+6))*m[0]*m[1];
    }
    return D;
}
template<int K> void print_state(const char* label,Scalar t,const Vector8<K>& s) {
    cout<<label;
    output(t);
    for(const auto& z:s)for(auto a:z.v)output(a);
    cout<<"\n";
}

template<int K> void run(int mode,double step,int maxsteps,Scalar tau,Mass m,Vector8<K>& state) {
    Series<K> poly;
    Scalar now(0.);
    int n=0;
    double minimum=1e100;
    ensure(double(tau)>0 && double(tau)<1e6 && maxsteps>0 && maxsteps<=500000 && step>1e-4 && step<=.34,"time domain");
    double mu[3]={double(m[0]+m[2]),double(m[1]+m[2]),double(m[0]+m[1])};
    for(;n<maxsteps;n++){
        auto z=values(state);
        double dt=1e50;
        array<double,3> scale;
        for(int i=0;i<3;i++){
            auto diff=[&](int j){return delta(z.data(),i,j);};
            double d=hypot(diff(0),diff(1)),u=hypot(diff(4),diff(5));
            ensure(isfinite(d) && d>1e-10 && d<1e5 && isfinite(u),"distance");
            minimum=min(minimum,d);
            scale[i]=ldexp(1.,-ilogb(d));
            dt=min(dt,d*sqrt(d/mu[i]));
            if(u>0)dt=min(dt,d/u);
        }
        dt*=step;
        ensure(dt>1e-16,"step too small");
        Scalar h(dt);
        bool last=!(h<tau-now);
        if(last)h=tau-now;
        auto out=poly.next(state,h,m,scale);
        if(mode){
            for(int j=0;j<2;j++){
                Scalar start=observed(state,m,j),finish=observed(out,m,j);
                bool positive=start<Scalar(0.);
                if((positive && !(finish<Scalar(0.)))|| (Scalar(0.)<start && !(Scalar(0.)<finish))){
                    Scalar lo(0.),hi(1.);
                    int steps=mode==2?TRACE_BITS:50;
                    for(int k=0;k<steps;k++){
                        auto mid=(lo+hi)*Scalar(.5);
                        auto val=observed(poly.at(mid),m,j);
                        if((val<Scalar(0.))==positive)lo=mid;
                        else hi=mid;
                    }
                    auto mid=(lo+hi)*Scalar(.5);
                    print_state(j?(positive?"a+":"a-"):(positive?"d+":"d-"),now+h*mid,poly.at(mid));
                }
            }
        }
        state=out;
        now=now+h;
        if(last){
            cout<<"steps "<<n+1<<" "<<minimum<<"\n";
            print_state("end",now,state);
            return;
        }
    }
    throw runtime_error("step limit");
}
template<int K> void prepare(int mode,double fraction,int limit){
    Mass masses{input(),input(),input()};
    auto x=input(),y=input(),tau=input();
    for(auto a:masses)ensure(double(a)>1e-8&&double(a)<1e3,"mass");
    Vector8<K> z{};
    z[0].v[0]=Scalar(-.5)-x;z[2].v[0]=Scalar(.5)-x;
    z[1].v[0]=z[3].v[0]=-y;
    if constexpr(K>1){
        z[0].v[1]=z[2].v[1]=Scalar(-1.);
        z[1].v[2]=z[3].v[2]=Scalar(-1.);
    }
    ensure(cin.good(),"bad packet");
    run(mode,fraction,limit,tau,masses,z);
}
} // namespace

int main(){
    try{
        std::cout<<std::setprecision(17);
        int dim,mode,limit;
        double step;
        std::cin>>dim>>mode>>step>>limit;
        ensure(mode>=0&&mode<=2 && (dim==1||dim==3),"bad mode");
        if(dim==3)prepare<3>(mode,step,limit);
        else prepare<1>(mode,step,limit);
        return 0;
    }catch(const std::exception& e){
        std::cerr<<e.what()<<"\n";return 2;
    }
}
