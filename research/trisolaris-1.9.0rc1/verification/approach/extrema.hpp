#pragma once
// Include after ../arb_euler/flow.hpp in a TRISOLARIS_WEIGHTED worker.
// A trajectory may be extended a little beyond the uncertain terminal brake.
// All its sampled states still belong to the periodic orbit, by reversibility.

#ifndef TRISOLARIS_WEIGHTED
#error "Weighted Newtonian coordinates required"
#endif
namespace {
struct ApproachMonitor {
    struct Values {
        Triple edge; // Squared lengths in physical pair order 13,23,12.
        B inertia;
        explicit Values(const State &z, bool derivative = false) {
            for (int j = 0; j < 3; ++j) {
                auto diff = [&](int k) {
                    return j == 2 ? z[k] - z[k + 2] : z[k + 2 * j];
                };
                B x = diff(0), y = diff(1);
                edge[j] = derivative ? (x * diff(4) + y * diff(5)) * 2
                                     : sq(x) + sq(y);
            }
            const auto &[a, b, c] = masses;
            inertia = (a * c * edge[0] + b * c * edge[1] + a * b * edge[2]) / (a + b + c);
        }
        static Triple metrics(const Triple &v, const B &inertia) {
            // min and second order statistics are nondecreasing in every
            // argument. This formula works even if ranks change or tie.
            B u = minimum(v[0], v[1]), w = maximum(v[0], v[1]);
            return {minimum(u, v[2]), maximum(u, minimum(w, v[2])), inertia};
        }
        Triple lower() const {
            return metrics({edge[0].lower(), edge[1].lower(), edge[2].lower()}, inertia.lower());
        }
        Triple upper() const {
            return metrics({edge[0].upperabs(), edge[1].upperabs(), edge[2].upperabs()},
                           inertia.upperabs());
        }
    };

    struct Candidate {
        State start, end, tube;
        B step, begin;
        size_t block;
    };

    struct Block {
        size_t count = 0;
        Triple bounds;
        void add(const Triple &lo) {
            for (int k = 0; k < 3; ++k)
                bounds[k] = count ? minimum(bounds[k], lo[k]).lower() : lo[k];
            ++count;
        }
    };

    struct Sample {
        B bound, time;
        Triple edges;
        bool ready = false;
    };

#ifdef APPROACH_NODES
    // At block boundaries use the same forward clock throughout. The
    // backward half has the same I with the sign of D reversed.
    vector<Triple> nodes;
    void node(const B &time, const State &state) {
        nodes.push_back({time, Values(state).inertia, Values(state, true).inertia / 2});
    }
#endif
    vector<Block> blocks;
    vector<Candidate> candidates;
    array<Sample, 3> witnesses;
    size_t steps = 0, splits = 0;
    bool done = false;
    B potential, half, nominal_end;
    Triple last;

    void observe(const Values &a, const B &time) {
        auto upper = a.upper();
        for (int k = 0; k < 3; ++k) {
            auto &s = witnesses[k];
            if (!s.ready || upper[k] < s.bound) {
                s.bound = upper[k].upperabs();
                s.time = time;
                s.edges = a.edge;
                s.ready = true;
            }
        }
    }

    static Triple lower(const Values &a, const Values &b, const State &z) {
        Values range(z), slope(z, true);
        auto min_on_step = [](const B &v, const B &dv, const B &x, const B &y) {
            if (dv.positive()) return maximum(v.lower(), x.lower()).lower();
            if ((-dv).positive()) return maximum(v.lower(), y.lower()).lower();
            return v.lower();
        };
        Triple w;
        for (int i = 0; i < 3; ++i)
            w[i] = min_on_step(range.edge[i], slope.edge[i], a.edge[i], b.edge[i]);
        return Values::metrics(w, min_on_step(range.inertia, slope.inertia, a.inertia, b.inertia));
    }

    bool refine(const Triple &lo) const {
        for (int j = 0; j < 3; ++j)
            if (lo[j] < witnesses[j].bound * (B(1) - B::pow2(-36))) return true;
        return false;
    }

    void step(const State &a, const State &b, const State &z, const B &h, const B &t) {
        test(!done && h.positive() && (nominal_end - t).has_zero(), "approach step continuity");
        const Values before(a), after(b);
        if (!steps) {
            const auto &[x, y, w] = masses;
            potential = x * w / sqrt(before.edge[0]) + y * w / sqrt(before.edge[1]) +
                        x * y / sqrt(before.edge[2]);
        }
        if (!(steps % 128)) {
            blocks.emplace_back();
#ifdef APPROACH_NODES
            node(t, a);
#endif
        }
        observe(before, t);
        observe(after, t + h);
        const auto lo = lower(before, after, z);
        if (refine(lo) && candidates.size() < 4096)
            candidates.push_back({a, b, z, h, t, blocks.size() - 1});
        else
            blocks.back().add(lo);
        nominal_end = t + h;
        ++steps;
    }


    // Evaluate q and v at a closed subinterval u of [0,1]. Time has
    // been normalized to one step. The Lagrange term is evaluated on
    // the *original* Picard tube, so no numerical interpolation is assumed.
    struct Arc {
        vector<State> coef;
        Arc(Series &series, const Candidate &c) : coef(degree + 1) {
            State z;
            series.evaluate(c.tube, c.step, &coef[degree], nullptr, true);
            series.evaluate(c.start, c.step, &z, nullptr, false);
            for (int k = 0; k < degree; ++k)
                for (int i = 0; i < 4; ++i) {
                    coef[k][i] = series.q[i].get(k);
                    coef[k][4 + i] = series.q[i].get(k + 1) * (k + 1) / c.step;
                }
        }
        State at(const B &u) const {
            State z = coef[degree];
            for (int k = degree - 1; k >= 0; --k)
                for (int i = 0; i < 8; ++i)
                    z[i] = coef[k][i] + u * z[i];
            for (const auto &x : z)
                test(arb_is_finite(x.a), "nonfinite approach polynomial");
            return z;
        }
    };

    Triple split(const Candidate &c, const Arc &arc, const Values &a, const Values &b,
                 const B &l, const B &r, const Triple &lo, int depth) {
        if (!depth || splits >= 4096 || !refine(lo)) return lo;
        ++splits;
        B mid = (l + r) / 2;
        Values sample(arc.at(mid));
        observe(sample, c.begin + mid * c.step);
        auto child = [&](const Values &x, const Values &y, const B &u, const B &v) {
            auto low = lower(x, y, arc.at(((u + v) / 2).extra((v - u) / 2)));
            for (int j = 0; j < 3; ++j)
                low[j] = maximum(low[j], lo[j]).lower();
            return split(c, arc, x, y, u, v, low, depth - 1);
        };
        Triple left = child(a, sample, l, mid);
        Triple right = child(sample, b, mid, r);
        for (int j = 0; j < 3; ++j)
            left[j] = minimum(left[j], right[j]).lower();
        return left;
    }

    void finish(const State &terminal, const B &halfTime) {
        test(!done && steps && halfTime.positive() && (halfTime - nominal_end).has_zero(),
             "incomplete approach coverage");
        half = halfTime;
        Values tail(terminal);
        last = tail.lower();
#ifdef APPROACH_NODES
        node(halfTime, terminal);
#endif
        observe(tail, half);
        Series series;
        for (const auto &c : candidates) {
            const Values a(c.start), b(c.end);
            auto lo = lower(a, b, c.tube);
            if (refine(lo) && splits < 4096) {
                Arc arc(series, c);
                lo = split(c, arc, a, b, B(0), B(1), lo, 28);
            }
            blocks[c.block].add(lo);
        }
        candidates.clear();
        done = true;
    }
    void write(ostream &out) const {
        test(done, "approach results not ready");
        auto emit = [&](const B &x) {
            test(arb_is_finite(x.a), "nonfinite approach result");
            out << " " << x.dump();
        };
        out << "approach_cover " << steps << " " << splits;
        emit(half);
        emit(nominal_end);
        emit(potential);
        out << "\n";
        for (size_t i = 0; i < blocks.size(); ++i) {
            out << "approach_block " << i << " " << blocks[i].count;
            for (const B &x : blocks[i].bounds) emit(x);
            out << "\n";
        }
#ifdef APPROACH_NODES
        for (size_t i = 0; i < nodes.size(); ++i) {
            out << "approach_node " << i;
            for (const B &v : nodes[i]) emit(v);
            out << "\n";
        }
#endif
        out << "approach_terminal";
        for (const B &x : last) emit(x);
        out << "\n";
        for (int k = 0; k < 3; ++k) {
            out << "approach_witness " << k;
            emit(witnesses[k].time);
            for (const B &x : witnesses[k].edges) emit(x);
            out << "\n";
        }
    }
};

} // namespace
