#pragma once
// Real balls and small matrix operations for the annulus solvers.
// Requires FLINT 3 with Arb. See the shooting supplement.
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

} // namespace
