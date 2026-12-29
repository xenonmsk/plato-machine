// Local Levi-Civita arcs. Included after the pinned Jet and State definitions.
// See LICENSE for the underlying Trisolaris integrator's copyright and terms.
struct Trace {
    double* y;
    int fail(int code) {y[0]=code; return code;}
    void closest(double r, int pair, double t) {
        if (r<y[4]) {y[4]=r; y[5]=pair; y[6]=t;}
    }
};
struct C {
    Jet x, y;
    C operator+(const C& b) const {return {x+b.x,y+b.y};}
    C operator-(const C& b) const {return {x-b.x,y-b.y};}
    C operator*(const C& b) const {return {x*b.x-y*b.y,x*b.y+y*b.x};}
    C operator*(const Jet& k) const {return {x*k,y*k};}
    C operator*(double k) const {return {x*k,y*k};}
    C bar() const {return {x,-y};}
    Jet dot(const C& b) const {return x*b.x+y*b.y;}
    Jet sq() const {return dot(*this);}
    C root() const {
        Jet n=sq().root();
        if(double(x.value)>=0) {Jet u=((n+x)*.5).root();return {u,y/(u*2)};}
        Jet v=((n-x)*.5).root();return {y/(v*2),v};
    }
    double mag() const {return std::hypot(double(x.value),double(y.value));}
};

struct LC {
    // z=q_b-q_a=w^2, R=q_c-(q_a+q_b)/2, V=dR/dt, p=dw/ds.
    // dt/ds = |w|^2.  H=|dz/dt|^2/4-1/|z|.  The third body is indexed by c.
    C w,p,R,V;
    Jet H,t;
    static LC enter(const State& u,int c) {
        C q[3]={{u[0],u[1]},{u[2],u[3]},{}};
        C v[3]={{u[4],u[5]},{u[6],u[7]},{}};
        q[2]=(q[0]+q[1])*(-1); v[2]=(v[0]+v[1])*(-1);
        int a=(c+1)%3, b=(c+2)%3;
        C w=(q[b]-q[a]).root(), dz=v[b]-v[a];
        return {w,(dz*w.bar())*.5,q[c]*1.5,v[c]*1.5,dz.sq()*.25-w.sq().inverse(),0.};
    }
    State exit(int c) const {
        C z=w*w, dz=p*w*(w.sq().inverse()*2);
        C q[3],v[3];
        int a=(c+1)%3,b=(c+2)%3;
        q[c]=R*Jet(Real(2.)/3); v[c]=V*Jet(Real(2.)/3);
        q[a]=(q[c]+z)*(-.5); q[b]=(z-q[c])*.5;
        v[a]=(v[c]+dz)*(-.5); v[b]=(dz-v[c])*.5;
        return {q[0].x,q[0].y,q[1].x,q[1].y,v[0].x,v[0].y,v[1].x,v[1].y};
    }
};
constexpr int nlc = 22;
struct Weight {
    C x[nlc]; Jet a[nlc],b[nlc],inv;
    C force(int k,C d) {
        x[k]=d;
        Jet norm;
        for(int j=0;j<=k;j++)norm=norm+x[j].dot(x[k-j]);
        a[k]=norm;
        if(!k) {inv=norm.inverse();b[0]=inv*inv.root();}
        else {
            Jet s;
            for(int j=1;j<=k;j++) s=s+a[j]*b[k-j]*(-2*k-j);
            b[k]=s*inv*Jet(Real(.5)/k);
        }
        C f;
        for(int j=0;j<=k;j++) f=f+x[j]*b[k-j];
        return f;
    }
};
struct LCStep {
    LC a[nlc+1];
    Weight A,B;
    Jet r[nlc];
    C F[nlc],G[nlc],wp[nlc],rw[nlc];
    double build(const LC& u) {
        a[0]=u;
        for(int k=0;k<nlc;k++) {
            C z,uv;
            Jet rr;
            for(int j=0;j<=k;j++) {
                z=z+a[j].w*a[k-j].w;
                rr=rr+a[j].w.dot(a[k-j].w);
                uv=uv+a[j].w*a[k-j].p;
            }
            r[k]=rr;wp[k]=uv;
            C fa=A.force(k,a[k].R+z*.5), fb=B.force(k,a[k].R-z*.5);
            F[k]=fb-fa; G[k]=(fa+fb)*(-1.5);
            C v;
            for(int j=0;j<=k;j++) v=v+a[j].w.bar()*r[k-j];
            rw[k]=v;
            C dp,dR,dV;
            Jet dH;
            for(int j=0;j<=k;j++) {
                int l=k-j;
                dp=dp+a[j].w*a[l].H+(rw[j]*F[l])*.5;
                dR=dR+a[j].V*r[l]; dV=dV+G[j]*r[l];
                dH=dH+wp[j].dot(F[l]);
            }
            Jet h(Real(1.)/(k+1));
            a[k+1]={a[k].p*h,dp*h,dR*h,dV*h,dH*h,rr*h};
        }
        double ds=1e10;
        for(int k=nlc-1;k<=nlc;k++) {
            auto& q=a[k];
            double z=std::max({q.w.mag(),q.p.mag(),q.R.mag(),q.V.mag(),
                        std::abs(double(q.H.value)),std::abs(double(q.t.value))});
            if(!std::isfinite(z))return 0.;
            if(z>0.) ds=std::min(ds,std::pow(tolerance/z,1./k));
        }
        return ds;
    }
    LC eval(double h) const {
        LC u=a[nlc];
        for(int k=nlc-1;k>=0;k--) {
            const auto& v=a[k];
            u={u.w*h+v.w,u.p*h+v.p,u.R*h+v.R,u.V*h+v.V,u.H*h+v.H,u.t*h+v.t};
        }
        return u;
    }
    // Magnitude sum for the proposed polynomial, not a rigorous tail bound.
    double variation(double h,bool R) const {
        double z=0.;
        for(int k=nlc;k>=1;k--) z=(z+(R?a[k].R:a[k].w).mag())*h;
        return z;
    }
    // The two syzygies near periapsis may be indistinguishable in physical
    // time. Test the axes of w/sqrt(R) separately and order in fictitious time.
    void sample(double h,double phi,double out[3]) const {
        double x=0,y=0,u=0,v=0,a1=0,b1=0;
        for(int k=nlc;k>=0;k--) {
            x=x*h+double(a[k].w.x.value); y=y*h+double(a[k].w.y.value);
            u=u*h+double(a[k].R.x.value); v=v*h+double(a[k].R.y.value);
            a1=a1*h+double(a[k].p.x.value); b1=b1*h+double(a[k].p.y.value);
        }
        double theta=.5*(phi+std::remainder(std::atan2(v,u)-phi,6.283185307179586));
        double c=std::cos(theta),s=std::sin(theta);
        out[0]=x*c+y*s; out[1]=y*c-x*s; out[2]=x*a1+y*b1;
    }
    int events(double h,int c,double start,Trace log,char* labels,int cap,int& n) const {
        double phi=std::atan2(double(a[0].R.y.value), double(a[0].R.x.value));
        double prev[3]; sample(0.,phi,prev);
        for(int j=0;j<4;j++) {
            double next[3];sample((j+1)*h/4,phi,next);
            double roots[2]{}; int kinds[2],count=0;
            for(int axis=0;axis<3;axis++) {
                if((prev[axis]<0&&next[axis]>=0)||(axis!=2&&prev[axis]>0&&next[axis]<=0)) {
                    double lo=j*h/4,hi=(j+1)*h/4,mid[3];
                    for(int i=0;i<55;i++){
                        double x=(lo+hi)/2;
                        sample(x,phi,mid);
                        if((prev[axis]<0)==(mid[axis]<0))lo=x;else hi=x;
                    }
                    if(axis==2) {
                        LC per=eval(hi);
                        double rmin=double(per.w.sq().value);
                        log.closest(rmin,c,start+double(per.t.value));
                        if(!(rmin>1e-24))return 14;
                    } else {
                        roots[count]=hi;kinds[count++]=axis;
                    }
                }
            }
            if(count==2) {
                if(roots[0]==roots[1])return 14;
                if(roots[0]>roots[1])std::swap(kinds[0],kinds[1]);
            }
            for(int i=0;i<count;i++) {
                if(n>=cap)return 5;
                labels[n++]='1'+(c+1+kinds[i])%3;
            }
            for(int j=0;j<3;j++)prev[j]=next[j];
        }
        return 0;
    }
};

// Keep s steps fixed in each local differentiation. The outgoing state and
// clock are jets at fixed chart time. Project to the physical section later.
int arc(State& u,int c,double E,Jet& time,double end,char* labels,int cap,int& n,
        Trace log,double factor) {
    LC z=LC::enter(u,c);
    LCStep step;
    ++log.y[7];
    for(int i=0;i<160;i++) {
        double r=double(z.w.sq().value),L=z.R.mag();
        if(i && (r>=.22*L || r*std::abs(E)>=.24)) {
            u=z.exit(c);
            time=time+z.t;
            return 0;
        }
        double ds=step.build(z)*factor;
        if(!(ds>1e-14&&ds<1e8))return 11;
        for(int j=0;j<30;j++) {
            double wr=z.w.mag()+step.variation(ds,false);
            double dr=step.variation(ds,true);
            if(wr*wr*std::abs(E)<.40 && dr<.20*L && wr*wr<.40*(L-dr))break;
            if(j==29)return 12;
            ds*=.5;
        }
        int status=step.events(ds,c,double(time.value),log,labels,cap,n);
        if(status)return status;
        LC next=step.eval(ds);
        ++log.y[8];
        if(!(double(next.t.value)>double(z.t.value)))return 13;
        if(double(time.value+next.t.value)>end)return 1;
        log.closest(double(next.w.sq().value),c,double(time.value+next.t.value));
        z=next;
    }
    return 15;
}
