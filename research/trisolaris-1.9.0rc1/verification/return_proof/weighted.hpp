// Positive-mass extension of the scaled chain recurrence. The force, spatial
// Jacobian and tail coefficients all retain the physical masses.
#pragma once
#include "../arb_chain/series.hpp"

namespace fast {
template <int L, bool Jac> struct Weighted {
    using R = F<L>;
    PairJet<L> p[3];
    R scale[3][3], ka, kb, kac, kbc, kwa, kwb;
    double kv[3];
    Poly<L> g[4][4], dq[4][8];
    double gt[4][4];
    void init(const State &s, const B &h, const Units &U) {
        const auto &[a, b, c] = masses;
        const B coeff[3][3] = {{-a - c, -b, -b}, {-a, -b - c, a}, {-c, c, -a - b}};
        if constexpr (Jac) {
            kac = R::from((a + c) * U.ratio[0][0]);
            kbc = R::from((b + c) * U.ratio[1][1]);
            ka = R::from(a * U.ratio[0][0]);
            kb = R::from(b * U.ratio[1][1]);
            kwa = R::from(a * U.ratio[2][2]);
            kwb = R::from(b * U.ratio[2][2]);
        }
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++)
                scale[i][j] = R::from(U.ratio[i][j] * coeff[i][j]);
            for (int j = 0; j < 2; j++) {
                auto v = [&](int k) { return i == 2 ? s[k] - s[k + 2] : s[i * 2 + k]; };
                p[i].q[j][0] = R::from(v(j) / U.length[i]);
                p[i].q[j][1] = R::from(h * v(4 + j) / U.length[i]);
            }
        }
        if constexpr (Jac)
            for (int i = 0; i < 4; i++)
                for (int j = 0; j < 8; j++) {
                    dq[i][j][0] = R::integer(i == j);
                    dq[i][j][1] = R::integer(i + 4 == j);
                }
    }
    void expand(int n) {
        for (int k = 0; k < n; k++) {
            for (auto &a : p)
                a.template make<Jac>(k);
            for (int i = 0; i < 3; i++)
                for (int j = 0; j < 2; j++) {
                    R v = R::zero();
                    for (int l = 0; l < 3; l++)
                        v.addmul(scale[i][l], p[l].force[j][k]);
                    v.close();
                    p[i].q[j][k + 2] = v / (k + 1) / (k + 2);
                }
            if constexpr (Jac) {
                for (int i = 0; i < 2; i++)
                    for (int j = 0; j < 2; j++) {
                        int a = i + j;
                        auto u = p[0].kernel[a][k];
                        auto v = p[1].kernel[a][k];
                        auto w = p[2].kernel[a][k];
                        g[i][j][k] = -kac * u - kwb * w;
                        g[i][j + 2][k] = kwb * w - kb * v;
                        g[i + 2][j][k] = kwa * w - ka * u;
                        g[i + 2][j + 2][k] = -kbc * v - kwa * w;
                    }
                for (int i = 0; i < 4; i++)
                    for (int j = 0; j < 8; j++) {
                        R z = R::zero();
                        for (int d = 0; d < 4; d++)
                            accumulate_poly<L>(z, g[i][d], dq[d][j], k);
                        z.close();
                        dq[i][j][k + 2] = z / (k + 1) / (k + 2);
                    }
            }
        }
    }
    void residual(int n) {
        for (auto &a : p)
            a.norms(n);
        double q = 0;
        bool covered = false;
        for (int loop = 0; loop < 15; loop++) {
            double f[3];
            for (int l = 0; l < 3; l++)
                f[l] = p[l].tail(n, q, false);
            double y = 0;
            for (int i = 0; i < 3; i++) {
                double e = 0;
                for (int l = 0; l < 3; l++)
                    e += scale[i][l].absup() * f[l];
                kv[i] = up(e / (n + 1));
                y = max(y, up(kv[i] / (n + 2)));
            }
            if (y <= q) {
                covered = true;
                break;
            }
            q = up(y * 1.25);
        }
        test(covered, "position tail");
        if constexpr (Jac) {
            for (auto &a : p)
                a.tail(n, q, true);
            for (int i = 0; i < 2; i++)
                for (int j = 0; j < 2; j++) {
                    double u = p[0].kernel_tail[i + j];
                    double v = p[1].kernel_tail[i + j];
                    double w = p[2].kernel_tail[i + j];
                    gt[i][j] = up(kac.absup() * u + kwb.absup() * w);
                    gt[i][j + 2] = up(kb.absup() * v + kwb.absup() * w);
                    gt[i + 2][j] = up(ka.absup() * u + kwa.absup() * w);
                    gt[i + 2][j + 2] = up(kbc.absup() * v + kwa.absup() * w);
                }
        }
    }

    // Return the Taylor sum and its derivative in unit step time.
    static pair<B, B> endpoint(int n, const Poly<L> &x, double vt) {
        R a = x[0], b = R::zero();
        for (int k = 1; k <= n + 1; k++) {
            a = a + x[k];
            b = b + x[k] * k;
        }
        return {a.out().extra(B::dbl(up(vt / (n + 2)))), b.out().extra(B::dbl(vt))};
    }
    void position(const State &in, State &out, const B &h, const Units &u, int n, bool rigorous) {
        init(in, h, u);
        expand(n);
        if (rigorous)
            residual(n);
        else
            kv[0] = kv[1] = 0;
        for (int i = 0; i < 4; i++) {
            int a = i / 2;
            auto v = endpoint(n, p[a].q[i % 2], kv[a]);
            out[i] = v.first * u.length[a];
            out[4 + i] = (v.second * u.length[a]) / h;
        }
    }
    void tangent(const State &in, Matrix &local, const B &h, const Units &u, int n, bool rigorous) {
        init(in, h, u);
        expand(n);
        double tail = 0;
        if (rigorous) {
            residual(n);
            Norm H[4][4], U[4];
            double w[4];
            for (int i = 0; i < 4; i++) {
                U[i].init(n, [&](int k) {
                    double m = 0;
                    for (int j = 0; j < 8; j++)
                        m = max(m, dq[i][j][k].absup());
                    return m;
                });
                w[i] = 0;
                for (int j = 0; j < 8; j++)
                    w[i] = max(w[i], up(dq[i][j][n].absup() + dq[i][j][n + 1].absup()));
            }
            double base = 0, factor = 0;
            for (int i = 0; i < 4; i++) {
                double b = 0, s = 0;
                for (int j = 0; j < 4; j++) {
                    auto &z = H[i][j];
                    z.init(n, [&](int k) { return g[i][j][k].absup(); });
                    b += z.high(n, U[j]) + gt[i][j] * U[j].sum[0] + (z.sum[0] + gt[i][j]) * w[j];
                    s += z.sum[0] + gt[i][j];
                }
                base = max(base, up(b));
                factor = max(factor, up(s / ((n + 1) * (n + 2))));
            }
            test(factor < .5, "variational tail");
            tail = up(base / ((1. - factor) * (n + 1)));
        }
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 8; j++) {
                auto v = endpoint(n, dq[i][j], tail);
                local.set(i, j, j < 4 ? v.first : v.first * h);
                local.set(i + 4, j, j < 4 ? v.second / h : v.second);
            }
    }
};
} // namespace fast
