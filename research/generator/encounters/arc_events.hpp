// Additional read-only tests on the physical Picard tubes. This source is
// used solely by the event replay, not by the benchmark or centre finder.
namespace event_audit {
B area(const State& q) {return q[0]*q[3]-q[1]*q[2];}
B deriv(const State& q) {
    return q[4]*q[3]+q[0]*q[7]-q[5]*q[2]-q[1]*q[6];
}
int sign(const B& v) { return v.positive()?1:(v<B(0)?-1:0); }
std::array<B,3> dots(const State& q) {
    B x=q[0]-q[2],y=q[1]-q[3];
    return {q[0]*x+q[1]*y,-q[2]*x-q[3]*y,q[0]*q[2]+q[1]*q[3]};
}
struct Recorder {
    int index=0,ambiguous=0;
    B clock;
    // The first step starts at an exact Euler collinearity. It contributes
    // one event when the two directed flights are joined, not two.
    void step(const State& a,const State& box,const State& b,const B& h) {
        ++index;
        B elapsed=clock;
        clock=clock+h;
        B over=area(box);
        if(sign(over)!=0){
            test(index>1,"Euler launch not in tube");
            return;
        }
        ambiguous++;
        B q=area(a),r=area(b),v=deriv(box);
        int start=sign(q),end=sign(r),sense=sign(v);
        if(index==1){
            test(!start && end && end==sense,"unresolved Euler departure");
            std::cerr<<"base "<<sense<<" "<<absolute_lower(v).dump()<<"\n";
            return;
        }
        test(start&&end,"uncertain mesh sign");
        if(start==end) {
            if(sense)return;
            B dt=(h/2).extra(h/2);
            // The interval derivative need not have constant sign to exclude
            // zero by the mean value theorem from either endpoint.
            test(sign(q+dt*v)==start || sign(r-dt*v)==end,"extra turn unresolved");
            return;
        }
        test(sense==end,"uncertain crossing slope");
        auto products=dots(box);
        int label=0;
        B margin(0);
        for(int i=0;i<3;i++)if(products[i]<B(0)){
            test(!label,"two middle bodies");
            label=i+1;
            margin=absolute_lower(products[i]);
        }
        test(label>0,"uncertain middle body");
        std::cerr<<"cross "<<index<<" "<<label<<" "<<sense
                 <<" "<<elapsed.dump()<<" "<<clock.dump()
                 <<" "<<absolute_lower(v).dump()<<" "<<margin.dump()<<"\n";
    }
    void end(const State& duration_tube) {
        int terminal=sign(area(duration_tube));
        test(terminal,"uncertain terminal area");
        std::cerr<<"done "<<index<<" "<<ambiguous<<" "<<terminal<<"\n";
    }
};
Recorder& observer(){ static Recorder audit;return audit; }
}
