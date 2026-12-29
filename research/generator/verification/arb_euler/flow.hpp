#pragma once
// Independent Euler-quarter existence check in relative Cartesian coordinates.
// Requires FLINT 3 with Arb support. See README.md for the proof and its scope.
#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
#include <flint/arb.h>
#include <flint/arb_mat.h>

namespace {
using namespace std;
slong bits = 192;
int degree = 52, variational = 32;
double fraction = 0.065;
void test(bool ok, const char *message) {
    if (!ok)
        throw runtime_error(message);
}
struct B {
    arb_t a;
    B() { arb_init(a); }
    B(int n) : B() { arb_set_si(a, n); }
    explicit B(arb_srcptr x) : B() { arb_set(a, x); }
    B(const B &x) : B(x.a) {}
    B(B &&x) noexcept : B() { arb_swap(a, x.a); }
    B &operator=(const B &x) {
        arb_set(a, x.a);
        return *this;
    }
    ~B() { arb_clear(a); }
    static B parse(const string &s) {
        B x;
        test(s.size() < 1200 && s.find_first_not_of("+-0123456789.eE") == string::npos &&
                 arb_set_str(x.a, s.c_str(), bits) == 0 && arb_is_finite(x.a),
             "invalid numeric input");
        return x;
    }
    static B dbl(double f) {
        B x;
        arb_set_d(x.a, f);
        return x;
    }
    static B pow2(int e) {
        B x(1);
        arb_mul_2exp_si(x.a, x.a, e);
        return x;
    }
    double approx() const { return arf_get_d(arb_midref(a), ARF_RND_NEAR); }
    bool positive() const { return arb_is_positive(a); }
    bool has_zero() const { return arb_contains_zero(a); }
    bool inside(const B &x) const { return arb_contains_interior(x.a, a); }
    B mid() const {
        B x;
        arb_get_mid_arb(x.a, a);
        return x;
    }
    B rad() const {
        B x;
        arb_get_rad_arb(x.a, a);
        return x;
    }
    B extra(const B &e) const {
        B x(*this);
        arb_add_error(x.a, e.a);
        return x;
    }
    B upperabs() const {
        B x;
        arb_get_abs_ubound_arf(arb_midref(x.a), a, bits);
        return x;
    }
    B lower() const {
        B x;
        arb_get_lbound_arf(arb_midref(x.a), a, bits);
        return x;
    }
    string show(int digits = 18) const {
        char *p = arb_get_str(a, digits, 0);
        string s(p);
        flint_free(p);
        return s;
    }
    string dump() const {
        char *p = arb_dump_str(a);
        string s(p);
        flint_free(p);
        return s;
    }
};
B operator+(const B &x, const B &y) {
    B v;
    arb_add(v.a, x.a, y.a, bits);
    return v;
}
B operator-(const B &x, const B &y) {
    B v;
    arb_sub(v.a, x.a, y.a, bits);
    return v;
}
B operator*(const B &x, const B &y) {
    B v;
    arb_mul(v.a, x.a, y.a, bits);
    return v;
}
B operator/(const B &x, const B &y) {
    B v;
    arb_div(v.a, x.a, y.a, bits);
    return v;
}
B operator*(const B &x, int n) {
    B v;
    arb_mul_si(v.a, x.a, n, bits);
    return v;
}
B operator/(const B &x, int n) {
    B v;
    arb_div_si(v.a, x.a, n, bits);
    return v;
}
B operator-(const B &x) {
    B v;
    arb_neg(v.a, x.a);
    return v;
}
bool operator<(const B &x, const B &y) { return arb_lt(x.a, y.a); }
B maximum(const B &x, const B &y) {
    B v;
    arb_max(v.a, x.a, y.a, bits);
    return v;
}
B minimum(const B &x, const B &y) {
    B v;
    arb_min(v.a, x.a, y.a, bits);
    return v;
}
B sqrt(const B &x) {
    test(x.positive(), "distance includes zero");
    B y;
    arb_sqrt(y.a, x.a, bits);
    return y;
}
B sq(const B &x) {
    B y;
    arb_sqr(y.a, x.a, bits);
    return y;
}
using State = array<B, 8>;
using Hessian = array<array<B, 4>, 4>;
using Pair = array<B, 2>;
using Triple = array<B, 3>;
using Tangent = array<array<B, 8>, 8>;

#ifdef TRISOLARIS_WEIGHTED
// Masses of labelled bodies 1, 2, 3. This header is compiled into a
// separate worker. The base Euler and scaled-chain builds stay unchanged.
Triple masses{1, 1, 1};
void set_masses(const B &a, const B &b, const B &c) {
    test(a.positive() && b.positive() && c.positive(), "nonpositive mass");
    masses = {a, b, c};
}
B acceleration(const array<Pair, 3> &z, int row) {
    const int j = row % 2;
    const auto &[a, b, c] = masses;
    if (row < 2)
        return -(a + c) * z[0][j] - b * (z[1][j] + z[2][j]);
    return -a * (z[0][j] - z[2][j]) - (b + c) * z[1][j];
}
#endif

struct Matrix {
    arb_mat_t m;
    explicit Matrix(int n = 9) { arb_mat_init(m, n, n); }
    Matrix(const Matrix &z) : Matrix(arb_mat_nrows(z.m)) { arb_mat_set(m, z.m); }
    Matrix(Matrix &&z) noexcept : Matrix(0) { arb_mat_swap(m, z.m); }
    Matrix &operator=(Matrix z) {
        arb_mat_swap(m, z.m);
        return *this;
    }
    ~Matrix() { arb_mat_clear(m); }
    B get(int i, int j) const { return B(arb_mat_entry(m, i, j)); }
    void set(int i, int j, const B &a) { arb_set(arb_mat_entry(m, i, j), a.a); }
    Matrix operator*(const Matrix &b) const {
        Matrix c(arb_mat_nrows(m));
        arb_mat_mul(c.m, m, b.m, bits);
        return c;
    }
};

// Each consecutive binary subtree encloses the whole product before it
// is combined with adjacent subtrees. No transition matrix is discarded.
struct Chain {
    vector<Matrix> blocks;
    size_t steps = 0;
    Matrix append(Matrix j) {
        for (size_t n = ++steps; !(n & 1); n >>= 1) {
            j = j * blocks.back();
            blocks.pop_back();
        }
        blocks.push_back(j);
        int i = static_cast<int>(blocks.size()) - 2;
        for (; i >= 0; --i)
            j = j * blocks[i];
        return j;
    }
};

struct Poly {
    arb_ptr c;
    const int n;
    Poly() : c(_arb_vec_init(degree + 3)), n(degree + 3) {}
    ~Poly() { _arb_vec_clear(c, n); }
    Poly(const Poly &) = delete;
    Poly &operator=(const Poly &) = delete;
    B get(int i) const { return B(c + i); }
    void put(int i, const B &t) { arb_set(c + i, t.a); }
    B dot(const Poly &y, int k, int start = 0) const {
        B z;
        arb_dot(z.a, nullptr, 0, c + start, 1, y.c + k - start, -1, k + 1 - start, bits);
        return z;
    }
};

struct Geometry {
    State f;
    Hessian g;
    B nearest2;
    B dilation_prime;
};
Hessian combine(const array<Triple, 3> &a) {
    Hessian g;
    for (int i = 0; i < 2; i++)
        for (int j = 0; j < 2; j++) {
            const int k = i + j;
            const B &p = a[2][k];
#ifdef TRISOLARIS_WEIGHTED
            const auto &[u, v, w] = masses;
            g[i][j] = -(u + w) * a[0][k] - v * p;
            g[i][2 + j] = v * (p - a[1][k]);
            g[2 + i][j] = u * (p - a[0][k]);
            g[2 + i][2 + j] = -(v + w) * a[1][k] - u * p;
#else
            g[i][j] = -a[0][k] * 2 - p;
            g[i][2 + j] = -a[1][k] + p;
            g[2 + i][j] = -a[0][k] + p;
            g[2 + i][2 + j] = -a[1][k] * 2 - p;
#endif
        }
    return g;
}
Geometry field(const State &y) {
    Geometry out;
    array<Triple, 3> a;
    array<Pair, 3> z;
    for (int i = 0; i < 3; i++) {
        B x = i == 2 ? y[0] - y[2] : y[2 * i], b = i == 2 ? y[1] - y[3] : y[2 * i + 1];
        B u = i == 2 ? y[4] - y[6] : y[4 + 2 * i], v = i == 2 ? y[5] - y[7] : y[5 + 2 * i];
        B len = sq(x) + sq(b);
        B inv = 1 / sqrt(len), cube = inv / len, five = cube / len;
        out.nearest2 = i ? minimum(out.nearest2, len.lower()) : len.lower();
#ifdef TRISOLARIS_WEIGHTED
        const auto &[m1, m2, m3] = masses;
        const B weight = i == 0 ? m1 * m3 : i == 1 ? m2 * m3 : m1 * m2;
        out.dilation_prime = out.dilation_prime +
                             weight * ((sq(u) + sq(v)) / (m1 + m2 + m3) - inv);
#else
        out.dilation_prime = out.dilation_prime + (sq(u) + sq(v)) / 3 - inv;
#endif
        z[i] = {x * cube, b * cube};
        a[i] = {cube - sq(x) * five * 3, -x * b * five * 3, cube - sq(b) * five * 3};
    }
    for (int i = 0; i < 4; i++)
        out.f[i] = y[4 + i];
#ifdef TRISOLARIS_WEIGHTED
    for (int j = 0; j < 4; j++)
        out.f[4 + j] = acceleration(z, j);
#else
    for (int i = 0; i < 2; i++) {
        out.f[4 + i] = -z[0][i] * 2 - z[1][i] - z[2][i];
        out.f[6 + i] = -z[0][i] - z[1][i] * 2 + z[2][i];
    }
#endif
    out.g = combine(a);
    return out;
}
B norm(const Hessian &g) {
    B n;
    for (auto &row : g) {
        B r;
        for (auto &x : row)
            r = r + x.upperabs();
        n = maximum(n, r);
    }
    return n.upperabs();
}
Geometry tube(State &z, const State &in, const B &span) {
    z = in;
    for (int it = 0; it < 16; it++) {
        auto info = field(z);
        bool success = true;
        for (int i = 0; i < 8; i++) {
            B image = in[i] + span * info.f[i];
            if (!image.inside(z[i])) {
                success = false;
                B pad = (image.rad() + in[i].rad()) / 4 + B::pow2(-int(bits) + 4);
                arb_union(z[i].a, in[i].a, image.a, bits);
                z[i] = z[i].extra(pad);
            }
        }
        if (success)
            return info;
    }
    throw runtime_error("Picard tube unresolved");
}

struct PairSeries {
    Poly x, y, d, length_dot, b, c, xx, xy;
    B recip;
    Pair force(int k, const B &u, const B &v, Triple *gradient) {
        x.put(k, u);
        y.put(k, v);
        B x2 = x.dot(x, k);
        B a = x2 + y.dot(y, k);
        d.put(k, a);
        length_dot.put(k, a * k);
        if (!k) {
            recip = 1 / a;
            b.put(0, recip / sqrt(a));
            if (gradient)
                c.put(0, b.get(0) * recip);
        } else {
            // For D^(-p/2), 2D B' + pD' B = 0.
            b.put(k, -recip * (d.dot(b, k, 1) + length_dot.dot(b, k, 1) / (2 * k)));
            if (gradient)
                c.put(k, -recip * (d.dot(c, k, 1) + length_dot.dot(c, k, 1) * 3 / (2 * k)));
        }
        if (gradient) {
            xx.put(k, x2);
            xy.put(k, x.dot(y, k));
            auto &g = *gradient;
            g[0] = b.get(k) - xx.dot(c, k) * 3;
            g[1] = -xy.dot(c, k) * 3;
            g[2] = -b.get(k) - g[0];
        }
        return {x.dot(b, k), y.dot(b, k)};
    }
};

struct Series {
    array<PairSeries, 3> pairs;
    array<Poly, 4> q;
    array<array<Poly, 4>, 4> g;
    array<array<Poly, 8>, 4> L;

    // Expand with respect to s = t/h, on [0,1]. Input/output tangent
    // variables are (r,s,h u,h w), so the velocity block is rescaled.
    void evaluate(const State &initial, const B &h, State *result, Tangent *jac, bool remainder) {
        B h2 = sq(h);
        for (int i = 0; i < 4; i++) {
            q[i].put(0, initial[i]);
            q[i].put(1, h * initial[4 + i]);
            if (jac)
                for (int j = 0; j < 8; j++) {
                    L[i][j].put(0, B(i == j));
                    L[i][j].put(1, B(i + 4 == j));
                }
        }
        if (result && !remainder)
            *result = initial;
        if (jac && !remainder)
            for (int i = 0; i < 8; i++)
                for (int j = 0; j < 8; j++)
                    (*jac)[i][j] = B(i == j);
        int top = result ? degree : variational;
        for (int k = 0; k < top; k++) {
            bool use = jac && k < variational;
            array<Pair, 3> z;
            array<Triple, 3> a;
            for (int l = 0; l < 3; l++) {
                B x = l == 2 ? q[0].get(k) - q[2].get(k) : q[2 * l].get(k);
                B y = l == 2 ? q[1].get(k) - q[3].get(k) : q[2 * l + 1].get(k);
                z[l] = pairs[l].force(k, x, y, use ? &a[l] : nullptr);
            }
            if (use) {
                auto m = combine(a);
                for (int i = 0; i < 4; i++)
                    for (int j = 0; j < 4; j++)
                        g[i][j].put(k, m[i][j]);
            }
            for (int i = 0; i < 4; i++) {
#ifdef TRISOLARIS_WEIGHTED
                B acc = acceleration(z, i);
#else
                auto b = i % 2;
                B acc = i < 2 ? -z[0][b] * 2 - z[1][b] - z[2][b] : -z[0][b] - z[1][b] * 2 + z[2][b];
#endif
                B vk = acc * h / (k + 1);
                q[i].put(k + 2, vk * h / (k + 2));
                if (result) {
                    if (k + 1 < degree && !remainder) {
                        (*result)[i] = (*result)[i] + q[i].get(k + 1);
                        (*result)[i + 4] = (*result)[i + 4] + vk;
                    } else if (k + 1 == degree && remainder) {
                        (*result)[i] = q[i].get(degree);
                        (*result)[i + 4] = vk;
                    }
                }
                if (!use)
                    continue;
                for (int j = 0; j < 8; j++) {
                    B response;
                    for (int d = 0; d < 4; d++)
                        response = response + g[i][d].dot(L[d][j], k);
                    B v = response * h2 / (k + 1);
                    L[i][j].put(k + 2, v / (k + 2));
                    if (k + 1 < variational && !remainder) {
                        (*jac)[i][j] = (*jac)[i][j] + L[i][j].get(k + 1);
                        (*jac)[i + 4][j] = (*jac)[i + 4][j] + v;
                    } else if (k + 1 == variational && remainder) {
                        (*jac)[i][j] = L[i][j].get(variational);
                        (*jac)[i + 4][j] = v;
                    }
                }
            }
        }
    }
};

struct Trajectory {
    State center, extension{};
    bool independent = false;
    Chain chain;
    Matrix accumulated;
    B closest2, radius;
    int final_sign_steps = 0, rest_ambiguous = 0;
    bool suffix = false;
    Series series;
    Trajectory(const B &x, const B &y, const B &r)
        : center{-1, 0, 1, 0, x * 3, y * 3, x * 3, y * 3}, radius(r) {
        arb_mat_one(accumulated.m);
        for (int i = 0; i < 8; i++) {
            B h = center[i].rad();
            accumulated.set(i, 8, B(0).extra(h));
            center[i] = center[i].mid();
        }
    }
    Trajectory(const State &y, const State &radii)
        : center(y), extension(radii), independent(true) {
        arb_mat_one(accumulated.m);
        for (int i = 0; i < 8; i++) {
            accumulated.set(i, 8, B(0).extra(center[i].rad()));
            center[i] = center[i].mid();
        }
    }
    State point() const {
        State p;
        for (int i = 0; i < 8; i++)
            p[i] = center[i] + accumulated.get(i, 8);
        return p;
    }
    B deriv(int i, int j) const {
        return (accumulated.get(i, 4 + j) + accumulated.get(i, 6 + j)) * 3;
    }
    State range() const {
        State box;
        for (int i = 0; i < 8; i++) {
            B e = accumulated.get(i, 8).upperabs();
            if (independent) {
                for (int k = 0; k < 8; k++)
                    e = e + extension[k].upperabs() * accumulated.get(i, k).upperabs();
            } else
                e = e + radius * (deriv(i, 0).upperabs() + deriv(i, 1).upperabs());
            box[i] = center[i].extra(e);
        }
        return box;
    }
    void guard(const Geometry &geom, const State &z) {
        if (!chain.steps)
            closest2 = geom.nearest2;
        else
            closest2 = minimum(closest2, geom.nearest2);
        bool rest = true;
        for (int i = 4; i < 8; i++)
            rest &= z[i].has_zero();
        if (rest)
            ++rest_ambiguous;
        if (geom.dilation_prime < B(0))
            ++final_sign_steps;
        else {
            if (rest || suffix)
                throw runtime_error("cannot exclude prior rest");
            final_sign_steps = 0;
        }
        suffix = suffix || rest;
    }
    void step(const B &h) {
        State box = range(), z, point, point_tail;
        Tangent j, j_tail;
        auto geom = tube(z, box, (h / 2).extra(h / 2));
        guard(geom, z);
        test(sq(h) * norm(geom.g) < B(1), "local Jacobian norm limit");
        series.evaluate(center, h, &point, nullptr, false);
        series.evaluate(box, h, nullptr, &j, false);
        series.evaluate(z, h, &point_tail, &j_tail, true);
        Matrix local;
        local.set(8, 8, B(1));
        for (int i = 0; i < 8; i++) {
            B err;
            for (int b = 0; b < 8; b++)
                err = err + j_tail[i][b].upperabs();
            // Each column of the normalized tangent flow has sup norm
            // bounded by exp(1) < 3 throughout the step.
            err = err * 3;
            for (int b = 0; b < 8; b++) {
                auto d = j[i][b].extra(err);
                if (i < 4 && b >= 4)
                    d = d * h;
                if (i >= 4 && b < 4)
                    d = d / h;
                local.set(i, b, d);
            }
            center[i] = point[i].mid();
            local.set(i, 8, B(0).extra(point[i].rad() + point_tail[i].upperabs()));
            test(arb_is_finite(center[i].a), "nonfinite centre");
        }
        accumulated = chain.append(local * accumulated_initial());
    }
    Matrix accumulated_initial() const {
        if (!chain.steps)
            return accumulated;
        Matrix id;
        arb_mat_one(id.m);
        return id;
    }
    double scale() const {
        double ret = numeric_limits<double>::infinity();
        for (int k = 0; k < 3; k++) {
            auto pair = [&](int i) {
                return k == 2 ? center[i].approx() - center[i + 2].approx()
                              : center[i + 2 * k].approx();
            };
            double d = hypot(pair(0), pair(1)), speed = hypot(pair(4), pair(5));
            ret = min(ret, d * std::sqrt(d));
            if (speed > 0)
                ret = min(ret, d / speed);
        }
        return fraction * ret;
    }
};

B absolute_lower(const B &x) {
    B z;
    arb_get_abs_lbound_arf(arb_midref(z.a), x.a, bits);
    return z;
}
B row_norm(const Matrix &x) {
    B r;
    for (int i = 0; i < arb_mat_nrows(x.m); i++) {
        B a;
        for (int j = 0; j < arb_mat_ncols(x.m); j++)
            a = a + x.get(i, j).upperabs();
        r = maximum(r, a);
    }
    return r.upperabs();
}

struct Flight {
    State point, box, rhs;
    Tangent jac;
    B distance;
    size_t steps;
};
[[maybe_unused]] Flight validated_flight(const State &initial, const State &radii,
                                         const B &duration, const B &time_radius, bool end_brake) {
    test(bits >= 96 && bits <= 640 && degree >= 16 && degree <= 150 && variational >= 8 &&
             variational <= degree && fraction >= 0.005 && fraction <= 0.15,
         "invalid profile");
    auto tr = time_radius.upperabs();
    test(tr < duration, "duration overlaps zero");
    Trajectory orbit(initial, radii);
    B left = duration;
    while (true) {
        double h = orbit.scale();
        test(isfinite(h) && h > 1e-16, "step underflow");
        bool last = left.approx() <= h * 1.1;
        B step = last ? left : B::dbl(h);
        test(step.positive(), "nonpositive step");
        orbit.step(step);
        if (last)
            break;
        left = left - step;
        test(orbit.chain.steps < 100000, "step limit");
    }
    Flight f;
    auto terminal = tube(f.box, orbit.range(), B(0).extra(tr));
    orbit.guard(terminal, f.box);
    if (end_brake)
        test(terminal.dilation_prime < B(0), "unresolved terminal brake");
    else
        test(!orbit.suffix, "possible interior rest");
    B a = tr * maximum(B(1), norm(terminal.g));
    test(a < B(1) / 2, "terminal time interval too large");
    f.point = orbit.point();
    f.distance = sqrt(orbit.closest2).lower();
    f.rhs = terminal.f;
    f.steps = orbit.chain.steps;
    for (int j = 0; j < 8; j++) {
        B col;
        for (int i = 0; i < 8; i++)
            col = maximum(col, orbit.accumulated.get(i, j).upperabs());
        for (int i = 0; i < 8; i++) {
            f.jac[i][j] = orbit.accumulated.get(i, j).extra(a * 2 * col);
            test(arb_is_finite(f.jac[i][j].a), "invalid flight derivative");
        }
        test(arb_is_finite(f.point[j].a) && arb_is_finite(f.box[j].a) && arb_is_finite(f.rhs[j].a),
             "invalid flight endpoint");
    }
    test(f.distance.positive(), "nonpositive distance lower bound");
    return f;
}
} // namespace
