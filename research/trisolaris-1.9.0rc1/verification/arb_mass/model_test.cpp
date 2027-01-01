// Regression test against inertial accelerations of all three bodies.
// The control uses a 3-4-5 triangle, so the distances are known exactly.
#define TRISOLARIS_WEIGHTED
#include "../arb_euler/flow.hpp"

namespace {
void compare(const B &x, const B &y, const char *where) {
    B d = x - y;
    test(d.has_zero() && d.upperabs() < B::pow2(-145), where);
}

void control(const Triple &weights) {
    set_masses(weights[0], weights[1], weights[2]);
    const array<Pair, 3> q{Pair{3, 0}, Pair{0, 4}, Pair{0, 0}};
    const array<Pair, 3> v{Pair{2, -1}, Pair{-3, 4}, Pair{-1, 2}};
    const int distance[3][3] = {{0, 5, 3}, {5, 0, 4}, {3, 4, 0}};
    array<Pair, 3> inertial{};
    array<array<B, 4>, 6> derivative{};
    Pair center{}, speed{};
    B total;
    for (int i = 0; i < 3; i++) {
        total = total + weights[i];
        for (int k = 0; k < 2; k++) {
            center[k] = center[k] + weights[i] * q[i][k];
            speed[k] = speed[k] + weights[i] * v[i][k];
        }
        for (int j = 0; j < 3; j++) {
            if (i == j)
                continue;
            const int r = distance[i][j];
            for (int k = 0; k < 2; k++) {
                B d = q[j][k] - q[i][k];
                inertial[i][k] = inertial[i][k] + weights[j] * d / (r * r * r);
                for (int t = 0; t < 4; t++) {
                    const int h = t / 2, l = t % 2;
                    B z = q[j][l] - q[i][l];
                    B grad = (B(k == l) - d * z * 3 / (r * r)) / (r * r * r);
                    auto &entry = derivative[2 * i + k][t];
                    entry = entry + weights[j] * grad * (int(h == j) - int(h == i));
                }
            }
        }
    }
    State initial;
    B dilation;
    for (int i = 0; i < 3; i++)
        for (int k = 0; k < 2; k++) {
            if (i < 2) {
                initial[2 * i + k] = q[i][k] - q[2][k];
                initial[4 + 2 * i + k] = v[i][k] - v[2][k];
            }
            B x = q[i][k] - center[k] / total;
            dilation =
                dilation + weights[i] * (sq(v[i][k] - speed[k] / total) + x * inertial[i][k]);
        }
    Geometry actual = field(initial);
    compare(actual.dilation_prime, dilation, "dilation derivative");
    Series series;
    State point;
    Tangent jet;
    B step = B(1) / 8;
    series.evaluate(initial, step, &point, &jet, false);
    for (int i = 0; i < 4; i++) {
        B acc = inertial[i / 2][i % 2] - inertial[2][i % 2];
        compare(actual.f[i + 4], acc, "inertial acceleration");
        compare(series.q[i].get(2), sq(step) * acc / 2, "Taylor acceleration");
        for (int j = 0; j < 4; j++) {
            B diff = derivative[i][j] - derivative[4 + i % 2][j];
            compare(actual.g[i][j], diff, "acceleration gradient");
            compare(series.L[i][j].get(2), sq(step) * diff / 2, "Taylor gradient");
        }
    }
}
} // namespace

int main() {
    try {
        control({1, 1, 1});
        array<int, 3> m{2, 3, 5};
        do {
            control({m[0], m[1], m[2]});
        } while (next_permutation(m.begin(), m.end()));
        cout << "Seven inertial controls passed.\n";
    } catch (const exception &e) {
        cerr << e.what() << "\n";
        return 1;
    }
}
