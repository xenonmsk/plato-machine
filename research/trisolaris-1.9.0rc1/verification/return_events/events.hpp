// Monitoring of simultaneous dilation and oriented-area crossings.
// Include after arb_euler/flow.hpp in a TRISOLARIS_WEIGHTED worker.
// A monitoring failure leaves the orbit inclusion intact, with no word claim.
#pragma once
#include <sstream>
#ifndef TRISOLARIS_WEIGHTED
#error "The event geometry needs positive, labelled masses"
#endif

namespace {
struct EventMonitor {
    struct Slice {
        State a, b, z;
        B h, t;
    };
    struct Event {
        bool section;
        int index;
        B t, slope;
        State z;
    };
    int steps = 0, subdivisions = 0;
    bool done = false;
    string failure;
    vector<Event> events;
    Slice pending;
    State first, last;
    B terminalTime;
    Series series;

    static int sign(const B &x) {
        return x.positive() ? 1 : (-x).positive() ? -1 : 0;
    }
    static B area(const State &y) { return y[0] * y[3] - y[1] * y[2]; }
    static B area_rate(const State &y) {
        return y[4] * y[3] - y[5] * y[2] + y[0] * y[7] - y[1] * y[6];
    }
    static B dilation(const State &y) {
        const auto &[a,b,c] = masses;
        return (a*c*(y[0]*y[4] + y[1]*y[5]) +
                b*c*(y[2]*y[6] + y[3]*y[7]) +
                a*b*((y[0]-y[2])*(y[4]-y[6])+(y[1]-y[3])*(y[5]-y[7])))/(a+b+c);
    }
    static B function(const State &y, bool section) {
        return section ? dilation(y) : area(y);
    }
    static B derivative(const State &y, bool section) {
        return section ? field(y).dilation_prime : area_rate(y);
    }
    static B intersect(const B &u, const B &v) {
        B out;
        test(arb_intersection(out.a, u.a, v.a, bits), "empty event intersection");
        return out;
    }
    static State restrict(const State &box, const State &sub, const B &shift) {
        B interval;
        arb_union(interval.a, B(0).a, shift.a, bits);
        State z;
        tube(z, sub, interval);
        for (int i = 0; i < 8; ++i)
            z[i] = intersect(z[i], box[i]);
        return z;
    }

    State value(const Slice &s, const B &center) {
        State pos, tail;
        series.evaluate(s.a, center, &pos, nullptr, false);
        series.evaluate(s.z, center, &tail, nullptr, true);
        for (int i = 0; i < 8; ++i)
            pos[i] = intersect(s.z[i], pos[i].extra(tail[i].upperabs()));
        return pos;
    }

    // Existence and uniqueness have been decided using endpoint signs and
    // the derivative across the whole step. Newton only tightens the bounds.
    void isolate(const Slice &s, bool section) {
        B window = (s.h / 2).extra(s.h / 2);
        State z = s.z;
        for (int j = 0; j < 5; ++j) {
            B center = window.mid();
            if (!(center.positive() && center < s.h))
                break;
            State p = value(s, center);
            State hull = restrict(s.z, p, window - center);
            B slope = derivative(hull, section);
            test(sign(slope) != 0, "non-transverse crossing");
            window = intersect(window, center - function(p, section) / slope);
            z = restrict(s.z, p, window - center);
        }
        test(function(z, section).has_zero(), "crossing lost in contraction");
        B slope = derivative(z, section);
        test(sign(slope) != 0, "unresolved slope");
        events.push_back({section, steps, s.t + window, slope, z});
    }


    void process(const Slice &s, int level) {
        const bool start = steps == 1 && s.t.has_zero();
        bool cross[2] = {false,false};
        for (int k = 0; k < 2; ++k) {
            if (sign(function(s.z, k))) {
                test(!(k && start), "missing initial section");
                continue;
            }
            const int rate = sign(derivative(s.z,k));
            if (!rate) {
                test(level < 18 && ++subdivisions < 100000, "multiple or unresolved event");
                B half = s.h / 2;
                auto p = value(s, half);
                process({s.a,p,restrict(s.z,s.a,half),half,s.t}, level+1);
                process({p,s.b,restrict(s.z,p,half),half,s.t+half}, level+1);
                return;
            }
            int before = sign(function(s.a,k)), after = sign(function(s.b,k));
            if (k && start) {
                test(!before && rate < 0 && after < 0, "initial rest not isolated");
                continue;
            }
            test(before && after, k ? "dilation at unresolved endpoint" :
                                    "area at unresolved endpoint");
            if (before != after) {
                test(rate == after, "event orientation");
                cross[k] = true;
            }
        }
        for (int k = 0; k < 2; ++k)
            if (cross[k])
                isolate(s,k);
    }

    void step(const State &a, const State &b, const State &z, const B &h, const B &t) {
        if (!failure.empty()) return;
        try {
            test(!done && h.positive(), "invalid event step");
            if (steps) {
                test((t - pending.t - pending.h).has_zero(), "step clock");
                for (int i = 0; i < 8; ++i)
                    test(arb_overlaps(a[i].a, pending.b[i].a),"disjoint step endpoints");
                process(pending, 0);
            } else {
                test(t.has_zero() && area(a).positive(), "invalid initial orientation");
                first = a;
            }
            pending = {a,b,z,h,t};
            ++steps;
        } catch (const exception &err) {
            failure = err.what();
        }
    }

    void finish(const State &terminal, const B &half) {
        if (!failure.empty()) return;
        try {
            test(steps > 1 && pending.t < half, "missing last step");
            test((pending.t + pending.h - half).has_zero(), "terminal clock");
            test((dilation(pending.a)).positive(), "last step not before brake");
            test(sign(area(pending.z)) && sign(area(pending.z)) == sign(area(terminal)),
                 "area on terminal tube");
            test(derivative(pending.z, true) < B(0) && derivative(terminal, true) < B(0),
                 "terminal dilation slope");
            for (int i = 0; i < 8; ++i) {
                test(arb_overlaps(pending.b[i].a, terminal[i].a),"terminal overlap");
                if (i >= 4)
                    test(first[i].has_zero() && terminal[i].has_zero(), "invalid brake");
            }
            last = terminal;
            terminalTime = half;
            done = true;
        } catch (const exception &err) {
            failure = err.what();
        }
    }

    void write(ostream &out) const {
        if (!failure.empty() || !done) {
            out << "event_unresolved " << steps << " " << failure << "\n";
            return;
        }
        out << "event_monitor 1 " << steps << " " << subdivisions << " " << events.size() << "\n";
        auto endpoint = [&](const string &key, const State &s) {
            out << key;
            for (const auto &x : s) out << " " << x.dump();
            out << "\n";
        };
        endpoint("event_initial", first);
        for (const auto &e : events) {
            out << (e.section ? "event_dilation " : "event_area ") << e.index
                << " " << e.t.dump() << " " << e.slope.dump();
            for (const auto &x : e.z) out << " " << x.dump();
            out << "\n";
        }
        endpoint("event_final", last);
        out << "event_end " << terminalTime.dump() << "\n";
    }
};
}
