#pragma once
namespace {
// Lohner-style moving frame. Let M denote the augmented local enclosure.
// Represent the accumulated product by a point basis K times an interval Z.
// Take K' = mid(M K) in the linear block. Keep the affine column of K zero.
// Thus Z' = (I + (K')^{-1}(M K - K')) Z. The interval inverse acts on
// the small defect only. The next step uses the enclosure K' Z'.
struct Frame {
    Matrix basis, error;
    Frame(const Trajectory &tr) : error(tr.accumulated) { arb_mat_one(basis.m); }
    Matrix append(const Matrix &local) {
        Matrix v = local * basis, inv;
        for (int i = 0; i < 8; i++)
            for (int j = 0; j < 8; j++)
                basis.set(i, j, v.get(i, j).mid());
        test(arb_mat_inv(inv.m, basis.m, bits), "moving frame not invertible");
        arb_mat_sub(v.m, v.m, basis.m, bits);
        Matrix w = inv * v;
        for (int i = 0; i < 9; i++)
            w.set(i, i, w.get(i, i) + 1);
        error = w * error;
        return basis * error;
    }

    void step(Trajectory &tr, const B &h, const State &box, const State &z, const Geometry &geom) {
        State point, point_tail;
        Tangent j, j_tail;
        auto &series = tr.series;
        auto &center = tr.center;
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

        tr.accumulated = append(local);
        ++tr.chain.steps;
    }
};
} // namespace
