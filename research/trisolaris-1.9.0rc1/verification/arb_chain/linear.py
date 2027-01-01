"""Full labelled variational return for a certified rest-to-rest chain."""

from flint import arb_mat as M


def symplectic_form():
    # In r=q1-q3, s=q2-q3 the velocity-to-momentum matrix is
    # G = [[2,-1],[-1,2]] tensor I_2 / 3. Its inverse has entries 2,1.
    form = M(8, 8)
    inverse = M(8, 8)
    for i in range(4):
        for j in (i, i ^ 2):
            form[i, j + 4] = 2 if i == j else -1
            form[i + 4, j] = -form[i, j + 4]
            inverse[i, j + 4] = -2 if i == j else -1
            inverse[i + 4, j] = -inverse[i, j + 4]
    return form / 3, inverse


def rotation(source, target):
    a, b = source[2] - source[0], source[3] - source[1]
    c, d = target[2] - target[0], target[3] - target[1]
    norm = a * a + b * b
    if not norm > 0:
        raise ValueError("rotation denominator")
    x, y = (a * c + b * d) / norm, (a * d - b * c) / norm
    if not (x * x + y * y).contains(1):
        raise ValueError("edge scales disagree")
    R = M(8, 8)
    for i in range(0, 8, 2):
        R[i, i] = R[i + 1, i + 1] = x
        R[i, i + 1] = -y
        R[i + 1, i] = y
    return R


def trace_bounds(jac, positions, balanced=True):
    """All changes of frame are constants along the exact reference orbit."""
    if len(jac) != len(positions) or not jac or len(jac) % 2:
        raise ValueError("leg count")
    form, inv = symplectic_form()
    flip, exchange, prod = M(8, 8), M(8, 8), M(8, 8)
    for j in range(8):
        flip[j, j] = 1 if j < 4 else -1
        exchange[j, j ^ 2] = -1
        prod[j, j] = 1

    def backward(x):
        return inv * x.transpose() * form

    blocks = []
    for j in range(0, len(jac), 2):
        transition = rotation(positions[j - 1], positions[j]) * flip if j else None
        if j and not balanced:
            prod = transition * prod
        # Left flight reversed, Euler half-turn with relabelling and
        # reversal of velocity, right flight forward.
        arc = jac[j + 1] * exchange * flip * backward(jac[j])
        if balanced:
            blocks.append(arc * transition if j else arc)
        else:
            prod = arc * prod
    if balanced:
        while len(blocks) > 1:
            blocks = [
                blocks[i + 1] * blocks[i] if i + 1 < len(blocks) else blocks[i]
                for i in range(0, len(blocks), 2)
            ]
        prod = blocks[0]
    # This map is anti-symplectic. The fixed frames at the brakes
    # commute with velocity reversal and cancel in the return trace.
    inverse = -backward(prod)
    whole = flip * inverse * flip * prod
    return whole.trace(), (whole * whole).trace()
