"""Exact algebra check for Thresholds.md §4, conditional on the mechanical equations."""
from fractions import Fraction as F


def check():
    # Evaluate the cubic deficit identities on individual monomials via
    # (exponent of u, exponent of a). Coefficients are rational integers.
    square = {(2, 0): 1, (1, 1): -2, (0, 2): 1}

    def multiply(left, right):
        result = {}
        for (i, j), c in left.items():
            for (s, t), d in right.items():
                key = (i + s, j + t)
                result[key] = result.get(key, 0) + c * d
        return {key: v for key, v in result.items() if v}

    assert multiply(square, {(1, 0): 1, (0, 1): 2}) == {
        (3, 0): 1, (1, 2): -3, (0, 3): 2
    }
    assert multiply(square, {(-2, 1): 1, (-1, 0): 2}) == {
        (-2, 3): 1, (0, 1): -3, (1, 0): 2
    }

    # L R^(-j) / R = R^(-j)[2P + R((6-j)U - 8 + 2j
    #                                    - (1-j^2/4) p^2/I)].
    # For j=0 the shift cancels the 2P term against the side forcing.
    powers = {0: F(1)}  # 3 x_i^(-3/2) > 1

    def add(n, c):
        powers[n] = powers.get(n, 0) + c

    for j, weight in enumerate((F(1, 2), F(2, 5), F(1, 6))):
        loss = 1 - F(j*j, 4)
        assert loss >= 0
        add(1-j, weight * ((6-j)*F(3, 2) - 8 + 2*j - 4*loss))
        add(-1-j, weight * 4*loss)
        if j:
            add(3-j, weight * F(9, 8))
            add(1-j, -weight * F(3, 2))
    powers = {n: c for n, c in powers.items() if c}
    assert powers == {2: F(9, 20), 1: -F(21, 16), 0: -F(1, 5),
                      -1: F(25, 12), -2: F(6, 5)}

    for j in (1, 2):
        c = powers.pop(-j)
        assert c > 0
        add(0, c * F(1+j, 2**j))
        add(1, -c * F(j, 2**(j+1)))
    assert powers == {2: F(9, 20), 1: -F(32, 15), 0: F(167, 60)}
    minimum = powers[0] - powers[1]**2/(4*powers[2])
    assert minimum == F(413, 1620) > F(1, 4)
    assert F(1, 6) > F(2, 5)**2
    print("Cubic identities and lower polynomial verified. Minimum", minimum)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to retain assertions")
    check()
