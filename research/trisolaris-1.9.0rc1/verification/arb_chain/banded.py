"""Dyadic residual of an untrusted numerical inverse for long chains.

The proof uses neither the reported conditioning of the LU factors nor a
floating-point rounding assumption on the solve. The full sparse product
is re-evaluated with integers and an outward interval error.
"""

from flint import arb as A


def residual(jac, values):
    import numpy as np
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import splu

    n = jac.nrows()
    src, dst, mid = [], [], []
    cols = [[] for _ in range(n)]
    norm = A(0)
    for i in range(n):
        error = A(0)
        for j in range(n):
            a = jac[i, j]
            if a.is_zero():
                continue
            if not a.is_finite():
                raise ValueError("Nonfinite derivative")
            m, e = map(int, a.mid().man_exp())
            q = (m << (120 + e)) if e >= -120 else (m >> (-e - 120))
            error += (a - A((q, -120))).abs_upper()
            cols[j].append((i, q))
            src.append(i)
            dst.append(j)
            mid.append(float(a.mid()))
        norm = max(norm, error.upper())
    lu = splu(coo_matrix((mid, (src, dst)), shape=(n, n)).tocsc())
    worst = 0
    inverse_norm = 0
    for k in range(0, n, 32):
        count = min(32, n - k)
        block = np.zeros((n, count))
        block[k : k + count] = np.eye(count)
        rows = lu.solve(block, trans="T").T
        for idx, row in enumerate(rows, k):
            c = [round(float(x) * (1 << 96)) for x in row]
            inverse_norm = max(inverse_norm, sum(map(abs, c)))
            gap = 0
            for j, col in enumerate(cols):
                v = 1 << 216 if idx == j else 0
                for i, x in col:
                    v -= c[i] * x
                gap += abs(v)
            worst = max(worst, gap)
    c_bound = A((inverse_norm, -96))
    delta = A((worst, -216)) + c_bound * norm
    eps = c_bound * max(x.abs_upper() for x in values.entries())
    return delta.upper(), eps.upper()
