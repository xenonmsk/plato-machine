"""Floating-point LU selects a preconditioner. Only integers enter the norm tests."""

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu

J_SCALE = 1 << 197
C_SCALE = 1 << 80


def fields(rows, der, m):
    # F: two velocity conditions, m-1 matched events, two velocities, 2m dilatations
    for i, a in enumerate(rows):
        stride = 12 if der else 4
        side = i % 2
        leg = i // 2
        k = leg + side
        for j in range(5):
            if j == 4:
                r = 4 * m + i
            elif j < 2 and k in [0, m]:
                continue
            elif k == m:
                r = 4 * m + j - 4
            elif k == 0:
                r = j - 2
            else:
                r = 2 + 4 * (k - 1) + j
            s = 1 if side or j >= 2 else -1
            offset = (18 if der else 0) + j * stride
            if der:
                for c in range(5):
                    start = offset + 2 * (c + 1)
                    yield (
                        r,
                        6 * leg + c + (side if c == 4 else 0),
                        s * a[start],
                        a[start + 1],
                    )
            else:
                yield r, 0, s * a[offset], a[offset + 1]


def bound(jacobian, values, bits, block=32):
    """Return the posterior error and dyadic norm bounds using strips of C."""
    if type(block) is not int or block <= 0:
        raise ValueError("Positive block size required")
    m = len(values) // 2
    if (
        not m
        or len(values) != len(jacobian)
        or len(values) != 2 * m
        or bits not in (197, 280, 392)
    ):
        raise ValueError("Unexpected proof dimensions")
    S = 1 << bits
    H = C_SCALE
    n = 6 * m
    ratio = S // J_SCALE
    f = np.zeros(n, dtype=object)
    fr = f.copy()
    for r, _, v, w in fields(values, False, m):
        f[r] += v
        fr[r] += w
    entries = [(r, c, v * ratio, w * ratio) for r, c, v, w in fields(jacobian, True, m)]
    rows, cols, g, _ = map(np.asarray, zip(*entries))
    lu = splu(coo_matrix((np.array([v / S for v in g]), (rows, cols)), shape=(n, n)).tocsc())
    # Column-wise sparse scatter, one occurrence per column in each group.
    bucket = [[] for _ in range(n)]
    for r, c, v, w in entries:
        bucket[c].append((r, v, w))
    blocks = []
    for k in range(max(map(len, bucket))):
        idx = [(j, *x[k]) for j, x in enumerate(bucket) if len(x) > k]
        js, rs, vs, ws = zip(*idx)
        blocks.append(
            (list(js), list(rs), np.array(vs, dtype=object), np.array(ws, dtype=object))
        )
    D = H * S
    defect = eps = 0
    for j in range(0, n, block):
        t = min(block, n - j)
        eye = np.zeros((n, t))
        ii = np.arange(t)
        eye[j + ii, ii] = 1.0
        C = np.asarray(
            [[int(x * H) for x in row] for row in lu.solve(eye, trans="T").T],
            dtype=object,
        )
        R = np.zeros((t, n), dtype=object)
        R[ii, j + ii] = D
        E = np.zeros(t, dtype=object)
        for js, rs, vs, ws in blocks:
            Z = C[:, rs]
            R[:, js] -= Z * vs
            E += abs(Z) @ ws
        defect = max(defect, max(abs(R).sum(1) + E))
        eps = max(eps, max(abs(C @ f) + abs(C) @ fr))
    if not (0 <= defect < D and eps >= 0):
        raise ArithmeticError("Contraction not established")
    radius = -((-eps * S) // (D - defect))
    return radius, dict(denominator=D, defect_num=defect, residual_num=eps)
