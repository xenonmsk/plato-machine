// Code adapted from Trisolaris (see LICENSE). The unregularized branch
// retains the original physical step limit, gate and event locator.
int integrate(State u,double* out,double E,double target,char* labels,int capacity,
              Trace log,double threshold,double factor) {
    TaylorStep step;
    Jet elapsed;
    double t=0;
    int n=0;
    log.y[4]=1.e100;
    double gate=.94*target,end=1.10*target;
    for(int k=0;k<4000;k++) {
        log.y[1]=k;log.y[2]=t;
        double r[3]; int c=0;
        for(int i=0;i<3;i++) {
            r[i]=std::sqrt(distance2(u,i));
            if(!(r[i]>0.))return log.fail(9);
            if(r[i]<r[c])c=i;
            log.closest(r[i],i,t);
        }
        for(int j=0;j<8;j++)log.y[20+j]=double(u[j].value);
        log.y[28]=r[c];log.y[29]=c;
        if(!(t<end))return log.fail(1);
        if(r[c]<threshold*std::min(r[(c+1)%3],r[(c+2)%3]) &&
              r[c]*std::abs(E)<threshold) {
            int status=arc(u,c,E,elapsed,end,labels,capacity,n,log,factor);
            if(status)return log.fail(status);
            t=double(elapsed.value);
            continue;
        }
        double h=step.build(u)*factor;
        log.y[3]=h;
        if(!std::isfinite(h))return log.fail(9);
        if(!(h>1e-10))return log.fail(2);
        if(!(h<target))return log.fail(8);
        State next=step.evaluate(h);
        bool arrived=t+h>gate && double(dilation(u).value)>0 && double(dilation(next).value)<=0;
        Jet tau(h);
        if(arrived) {
            double root=h; State stop;
            Jet local;
            if(!section_time(step,root,stop,local,log.y+30))return log.fail(int(log.y[30]));
            if(t+root<gate)arrived=false;
            else{
                if(t+root>end)return log.fail(4);
                h=root; next=stop;tau=local;
            }
        }
        if(area(u)*area(next)<0) {
            if(n>=capacity)return log.fail(5);
            labels[n++]='0'+crossing(step,h,area(u));
        }
        elapsed=elapsed+tau;
        t=threshold>0?double(elapsed.value):t+h;
        u=next;
        if(arrived) {
            for(int i=0;i<3;i++)log.closest(std::sqrt(distance2(u,i)),i,t);
            auto ch=chart(u);
            for(int i=0;i<4;i++){
                out[i]=double(ch[i].value);
                for(int j=0;j<4;j++)out[4+4*i+j]=double(ch[i].grad[j]);
                log.y[9+i]=double(elapsed.grad[i]);
                log.y[16+i]=double(tau.grad[i]);
            }
            out[20]=t;out[21]=log.y[4];out[22]=n;out[23]=k+1;
            for(int j=0;j<8;j++)out[24+j]=double(u[j].value);
            log.y[13]=double(dilation(u).value);
            double K=0,U=0;
            for(int j=4;j<8;j++)K+=double((u[j]+u[j^2]*.5).value*u[j].value);
            for(int j=0;j<3;j++)U+=1/std::sqrt(distance2(u,j));
            log.y[14]=2*K-U;log.y[15]=K-U-E;
            for(int j=0;j<32;j++)if(!std::isfinite(out[j]))return log.fail(10);
            for(int j=0;j<20;j++)if(!std::isfinite(log.y[j]))return log.fail(10);
            return 0;
        }
    }
    return log.fail(6);
}
} // anonymous namespace

extern "C" int traced(int count,const double* x,double* y,double E,double target,
    char* labels,int capacity,double* trace,double threshold,double factor) {
    for(int i=0;i<count;i++,x+=4) {
        Jet a=x[0],b=x[1],u=x[2],v=x[3];
        if(!(x[0]<-x[0]-x[1]&&-x[0]-x[1]<x[1]))return 100*(2*i+1)+7;
        a.grad[0]=b.grad[1]=u.grad[2]=v.grad[3]=1;
        Jet w=-(a*2+b)*v/(a+b*2);
        Jet U=(b-a).inverse()+(-a*2-b).inverse()+(a+b*2).inverse();
        Jet D=(U+Jet(E))*4-u*u*3-(v*v+w*w+v*w)*4;
        if(!(double(D.value)>0))return 100*(2*i+1)+7;
        Jet speed=(D.root()-u)*.5;
        if(x[0]==-1&&x[1]==1&&x[2]>0&&E==3*(x[2]*x[2]+x[3]*x[3])-2.5)speed.value=u.value;
        for(int j=0;j<2;j++,y+=32,trace+=33,labels+=capacity) {
            State s=j?State{-b,0,-a,0,speed,w,u,v}:State{a,0,b,0,u,v,speed,w};
            int result=integrate(s,y,E,target,labels,capacity,{trace},threshold,factor);
            if(result)return 100*(2*i+j+1)+result;
        }
    }
    return 0;
}
