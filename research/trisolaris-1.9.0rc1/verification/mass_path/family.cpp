// A boundary-value proof in relative coordinates with independently varying
// mass ratios m2/m1 and m3/m1. All bounds, including Green blocks, use Arb.
#define TRISOLARIS_WEIGHTED
#include "../arb_euler/flow.hpp"

namespace {
using Columns = array<State, 2>;
using Row = array<B, 4>;
using Local = array<Row, 2>;
using Vec = array<B, 3>;
using Weights = vector<State>;
B width;

void report(const string &key, const B &x) {
    test(arb_is_finite(x.a), "nonfinite output");
    cout << key << " " << x.dump() << "\n";
}
B sumabs(const B &x, const B &y) { return (x.upperabs() + y.upperabs()).upperabs(); }
Matrix eye() {
    Matrix t(8);
    arb_mat_one(t.m);
    return t;
}
Matrix add(const Matrix &x, const Matrix &y) {
    Matrix z(8);
    arb_mat_add(z.m, x.m, y.m, bits);
    return z;
}
State mv(const Matrix &x, const State &v) {
    State w;
    for (int i = 0; i < 8; i++)
        for (int j = 0; j < 8; j++)
            w[i] = w[i] + x.get(i, j) * v[j];
    return w;
}
Local source(const array<Pair, 3> &f) {
    Local v;
    for (int i = 0; i < 4; i++) {
        int k = i % 2;
        v[0][i] = i < 2 ? -f[1][k] - f[2][k] : -f[1][k];
        v[1][i] = i < 2 ? -f[0][k] : -f[1][k];
    }
    return v;
}
// Supremum of both parameter forcing terms in physical coordinates.
B forcing(const State &z) {
    array<Pair, 3> f;
    for (int i = 0; i < 3; i++) {
        auto q = [&](int j) { return i < 2 ? z[2 * i + j] : z[j] - z[2 + j]; };
        auto x = q(0), y = q(1), d = sq(x) + sq(y);
        auto inv = 1 / (d * sqrt(d));
        f[i] = {x * inv, y * inv};
    }
    B bound;
    for (const auto &r : source(f))
        for (const auto &x : r)
            bound = maximum(bound, x.upperabs());
    return bound.upperabs();
}
struct Param {
    array<array<Poly, 4>, 2> w;
    // Uses the pair series and Jacobian from an immediately preceding
    // Series::evaluate call. Input is a fixed initial state.
    Columns eval(const Series &series, const B &h, bool last) {
        Columns res{};
        for (int m = 0; m < 2; m++)
            for (int i = 0; i < 4; i++) {
                w[m][i].put(0, 0);
                w[m][i].put(1, 0);
            }
        for (int k = 0; k < variational; k++) {
            array<Pair, 3> f;
            for (int p = 0; p < 3; p++) {
                auto &pair = series.pairs[p];
                f[p] = {pair.x.dot(pair.b, k), pair.y.dot(pair.b, k)};
            }
            Local rhs = source(f);
            for (int m = 0; m < 2; m++)
                for (int i = 0; i < 4; i++) {
                    B a = rhs[m][i];
                    for (int d = 0; d < 4; d++)
                        a = a + series.g[i][d].dot(w[m][d], k);
                    auto v = sq(h) * a / (k + 1);
                    w[m][i].put(k + 2, v / (k + 2));
                    if ((k + 1 == variational) == last) {
                        res[m][i] = res[m][i] + w[m][i].get(k + 1);
                        res[m][i + 4] = res[m][i + 4] + v;
                    }
                }
        }
        return res;
    }
};
struct Arc {
    B h;
    State start, defect;
    Matrix nom{8};
    Columns mass;
};
struct Reference {
    Triple m;
    Vec p;
    State stop;
    vector<Arc> arc;
    B clear{1}, lever;
    int skip = -1;
    Param sensitivity;
    Series series;
    int suffix = 0;
    bool locked = false;
    void check(const Geometry &g, const State &tube, int index) {
        clear = minimum(clear, g.nearest2.lower());
        bool rest = true;
        for (int i = 4; i < 8; i++)
            rest &= tube[i].has_zero();
        if (index == 0) {
            test(g.dilation_prime < B(0), "initial rest");
            return;
        }
        if (g.dilation_prime < B(0)) {
            suffix++;
            locked |= rest;
        } else {
            test(!rest && !locked, "possible intermediate brake");
            suffix = 0;
        }
    }
    void set(bool wide) {
        set_masses(m[0], wide ? m[1].extra(width) : m[1], wide ? m[2].extra(width) : m[2]);
    }
    explicit Reference(Vec initial, Triple mass) : m(mass), p(initial) {
        set(false);
        State s = {-B(1) / 2 - p[0], -p[1], B(1) / 2 - p[0], -p[1], 0, 0, 0, 0};
        for (auto &x : s)
            test(arb_is_exact(x.a), "launch rounding");
        B left = p[2];
        for (;;) {
            Trajectory scale(s, State{});
            double t = scale.scale();
            bool last = left.approx() <= t * 1.08;
            B h = last ? left : B::dbl(t);
            test(h.positive() && arb_is_exact(h.a) && arc.size() < 700, "time mesh");
            arc.emplace_back();
            Arc &a = arc.back();
            a.h = h;
            a.start = s;
            State value, z, rem;
            Tangent j;
            tube(z, s, (h / 2).extra(h / 2));
            series.evaluate(s, h, &value, &j, false);
            a.mass = sensitivity.eval(series, h, false);
            series.evaluate(z, h, &rem, nullptr, true);
            for (int i = 0; i < 8; i++) {
                s[i] = value[i].mid();
                a.defect[i] = (value[i].rad() + rem[i].upperabs()).upperabs();
                for (auto &col : a.mass)
                    col[i] = (i < 4 ? col[i] : col[i] / h).mid();
                for (int k = 0; k < 8; k++) {
                    B v = j[i][k];
                    if (i < 4 && k >= 4)
                        v = v * h;
                    if (i >= 4 && k < 4)
                        v = v / h;
                    a.nom.set(i, k, v.mid());
                }
            }
            if (last)
                break;
            left = left - h;
        }
        stop = s;
        test(arc.size() > 2, "too few arcs");
        B chosen;
        for (int i = 0; i < 4; i++) {
            auto x = absolute_lower(moment(stop)[i]);
            if (chosen < x) {
                chosen = x;
                skip = i;
            }
        }
        test(skip >= 0, "angular pivot");
    }
    Row moment(const State &z) {
        B u = masses[0], v = masses[1], w = masses[2];
        Row out;
        for (int i = 0; i < 4; i++) {
            int j = i ^ 1;
            auto z0 = z[j % 2], z1 = z[2 + j % 2];
            out[i] = (i < 2 ? u * ((v + w) * z0 - v * z1) : v * ((u + w) * z1 - u * z0)) *
                     (i % 2 ? 1 : -1);
        }
        return out;
    }
};
struct Boundary {
    Reference &r;
    int n;
    vector<Matrix> lift;
    Matrix Q{8};
    State accel;
    vector<Columns> slope;
    Weights bounds;
    explicit Boundary(Reference &ref, double margin)
        : r(ref), n(r.arc.size()), slope(n + 1), bounds(n + 1) {
        Matrix A(8);
        for (int i = 0; i < 4; i++)
            A.set(i, i % 2, -1);
        lift.push_back(A);
        State a, b;
        for (auto &leg : r.arc) {
            lift.push_back(leg.nom * lift.back());
            a = mv(leg.nom, a);
            b = mv(leg.nom, b);
            for (int i = 0; i < 8; i++) {
                a[i] = a[i] + leg.mass[0][i];
                b[i] = b[i] + leg.mass[1][i];
            }
        }
        accel = field(r.stop).f;
        Matrix J(3), c(3);
        int row = 0;
        for (int i = 4; i < 8; i++)
            if (i != 4 + r.skip) {
                for (int j = 0; j < 2; j++)
                    J.set(row, j, lift[n].get(i, j));
                accel[i] = accel[i].mid();
                J.set(row++, 2, accel[i]);
            }
        test(arb_mat_inv(c.m, J.m, bits), "unresolved BVP inverse");
        row = 0;
        for (int i = 4; i < 8; i++)
            if (i != 4 + r.skip) {
                for (int j = 0; j < 3; j++)
                    Q.set(j, i, -c.get(j, row));
                row++;
            }
        slope[0] = {mv(Q, a), mv(Q, b)};
        for (int i = 0; i < n; i++) {
            auto &leg = r.arc[i];
            for (int m = 0; m < 2; m++) {
                State v = mv(leg.nom, i > 0 ? slope[i][m] : mv(lift[0], slope[0][m]));
                for (int l = 0; l < 8; l++)
                    slope[i + 1][m][l] = v[l] + leg.mass[m][l];
            }
        }
        for (int i = 0; i <= n; i++)
            for (int j = 0; j < 8; j++) {
                auto row = sumabs(slope[i][0][j], slope[i][1][j]);
                bounds[i][j] = (B::dbl(margin) * (row + B::dbl(.20))).upperabs();
            }
    }
    State range(int i, const State &s) {
        State v = s;
        if (i == 0)
            for (int j = 0; j < 4; j++)
                v[j] = v[j].extra(bounds[0][j % 2] * width);
        else
            for (int j = 0; j < 8; j++)
                v[j] = v[j].extra(bounds[i][j] * width);
        return v;
    }
    State validate_step(int i) {
        Arc &a = r.arc[i];
        auto h = a.h;
        auto box = range(i, a.start);
        State z;
        Tangent j, tail;
        auto g = tube(z, box, (h / 2).extra(h / 2));
        r.check(g, z, i);
        test(sq(h) * norm(g.g) < B(1), "step too long");
        r.series.evaluate(box, h, nullptr, &j, false);
        auto p = r.sensitivity.eval(r.series, h, false);
        r.series.evaluate(z, h, nullptr, &tail, true);
        auto rem = r.sensitivity.eval(r.series, h, true);
        B force = sq(h) * forcing(z);
        State err;
        for (int v = 0; v < 8; v++) {
            B t;
            for (int l = 0; l < 8; l++)
                t = t + tail[v][l].upperabs();
            t = t * 3;
            err[v] = a.defect[v] / width;
            for (int m = 0; m < 2; m++) {
                auto col = p[m][v].extra(rem[m][v].upperabs() + t * force);
                if (v >= 4)
                    col = col / h;
                err[v] = err[v] + (col - a.mass[m][v]).upperabs();
            }
            for (int l = 0; l < 8; l++) {
                B t1 = j[v][l].extra(t);
                if (v < 4 && l >= 4)
                    t1 = t1 * h;
                if (v >= 4 && l < 4)
                    t1 = t1 / h;
                if (i || l < 4)
                    err[v] = err[v] + (t1 - a.nom.get(v, l)).upperabs() * bounds[i][i ? l : l % 2];
            }
            err[v] = err[v].upperabs();
        }
        return err;
    }
    State validate_end() {
        State z;
        auto t = bounds[0][2] * width;
        test(t < r.arc.back().h && t < r.p[2], "terminal uncertainty");
        auto g = tube(z, range(n, r.stop), B(0).extra(t));
        r.check(g, z, n);
        test(g.dilation_prime < B(0) && r.suffix >= 2, "terminal rest");
        r.lever = absolute_lower(r.moment(z)[r.skip]);
        test(r.lever.positive(), "angular momentum");
        B a = t * maximum(B(1), norm(g.g));
        test(a < B(1) / 2, "time shift");
        B maxrad;
        for (const auto &b : bounds[n])
            maxrad = maximum(maxrad, b);
        B extra = a * 2 * maxrad + t * 4 * forcing(z);
        State w;
        for (int i = 4; i < 8; i++)
            if (i != 4 + r.skip)
                w[i] = (r.stop[i].upperabs() / width + extra +
                        (g.f[i] - accel[i]).upperabs() * bounds[0][2])
                           .upperabs();
        return w;
    }
    void check_all() {
        r.set(true);
        test((r.p[1] - width * bounds[0][1]).positive(), "collinear release");
        Weights e;
        for (int i = 0; i < n; i++)
            e.push_back(validate_step(i));
        State last = validate_end();
        Matrix id = eye();
        Weights total(n + 1), center_error(n + 1);
        State terminal{};
        for (int i = 4; i < 8; i++)
            if (i != 4 + r.skip)
                terminal[i] = r.stop[i].upperabs();
        // A source at seam i contributes -J^{-1} P U(N,i+1) to
        // the release. Propagate that correction to every seam.
        auto push = [&](int i, const Matrix &start, const State &rhs) {
            Matrix m = start;
            const State &defect = i == n ? terminal : r.arc[i].defect;
            for (int j = 0; j <= n; j++) {
                for (int a = 0; a < (j ? 8 : 3); a++) {
                    B delta, base;
                    for (int b = 0; b < 8; b++) {
                        auto k = m.get(a, b).upperabs();
                        delta = delta + k * rhs[b];
                        base = base + k * defect[b];
                    }
                    center_error[j][a] = center_error[j][a] + base;
                    total[j][a] = total[j][a] + delta;
                }
                if (j < n) {
                    if (!j)
                        m = lift[0] * m;
                    m = r.arc[j].nom * m;
                    if (i == j)
                        m = add(m, id);
                }
            }
        };
        Matrix back = Q;
        push(n, back, last);
        for (int i = n - 1; i >= 0; i--) {
            push(i, back, e[i]);
            back = back * r.arc[i].nom;
        }
        B peak, nominal, lip;

        for (int i = 0; i <= n; i++)
            for (int k = 0; k < (i ? 8 : 3); k++) {
                B val = (total[i][k].upperabs() + sumabs(slope[i][0][k], slope[i][1][k])) /
                        bounds[i][k];
                nominal = maximum(nominal, (center_error[i][k] / bounds[i][k]).upperabs());
                lip = maximum(lip, (total[i][k] / bounds[i][k]).upperabs());

                peak = maximum(peak, val.upperabs());
            }

        test(peak < B(1), "boundary contraction failed");
        test(r.clear.positive(), "separation");
        test(lip < B(1), "Lipschitz test");
        report("inclusion", peak);
        report("lipschitz", lip);
        report("mass2", masses[1]);
        report("mass3", masses[2]);
        report("center_error", nominal);
        report("distance", sqrt(r.clear).lower());
        report("lever", r.lever);
        for (int j = 0; j < 3; j++) {
            auto key = string(j == 0 ? "x" : j == 1 ? "y" : "half");
            auto a = r.p[j].extra(width * bounds[0][j]);
            report(key, a);
            report(key + "_nominal", r.p[j].extra(nominal * bounds[0][j] / (1 - lip)));
            report(key + "_b", slope[0][0][j].extra(total[0][j].upperabs()));
            report(key + "_c", slope[0][1][j].extra(total[0][j].upperabs()));
        }
        cout << "arcs " << n << "\n"
             << "terminal_steps " << r.suffix << "\n"
             << "omitted " << r.skip << "\n";
    }
};
} // namespace
int main(int argc, char **argv) {
    try {
        test(argc == 10, "x y T b c bits massbits fraction slack");
        bits = stoi(argv[6]);
        int exponent = stoi(argv[7]);
        width = B::pow2(-exponent);
        fraction = stod(argv[8]);
        double padding = stod(argv[9]);
        test(bits >= 130 && bits <= 320 && exponent > 5 && exponent <= 90 && fraction >= .03 &&
                 fraction <= .14 && padding > 1. && padding <= 4.,
             "profile");
        degree = 88;
        variational = 24;
        Triple m = {1, B::parse(argv[4]), B::parse(argv[5])};
        auto save = bits;
        bits = save - 16;
        Vec p = {B::parse(argv[1]).mid(), B::parse(argv[2]).mid(), (B::parse(argv[3]) / 2).mid()};
        bits = save;
        test(p[1].positive() && p[2].positive(), "launch");
        Reference r(p, m);
        Boundary(r, padding).check_all();
        cout << "success\n";
    } catch (const exception &e) {
        cerr << "inconclusive: " << e.what() << "\n";
        return 2;
    }
}
