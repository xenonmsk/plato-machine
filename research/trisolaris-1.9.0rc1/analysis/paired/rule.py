"""Parent-only axis predictions for primitive reflected returns of either parity."""

import json
import math
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(HERE.parent / "returns"))
from forecast import FILES, B, coefficients, outward, potential, project, require, sha  # noqa: E402

SCALE = 10**22
TARGETS = ((10, 2, 1), (8, 2, 1), (3, 1, 2))
CAP = 105
WORD = "32121212121212123"
ARMS = ("ordinary", "axis")


def forecast(c, q, mode, j):
    k = mode - 1
    chi = 1 if q % 2 == 0 else 2
    delta = 2 * B.pi() * (B(j) / q - c["freq"][k])
    t = c["tau"][k, k]
    action = delta / t
    require(action > 0 and 0 < j < q and math.gcd(j, q) == 1, "not an admissible axis proposal")
    r = action.sqrt()
    shift = -c["e"].sqrt() * action * delta / 4
    require(not shift.contains(0), "sign not resolved in model")
    center = c["t"] * c["e"] * c["e"].sqrt()

    def interval(z):
        return outward(z, SCALE)

    def seed(x, y, time):
        E = potential(x, y, c["m"])
        return dict(
            x=str(float(x)),
            y=str(float(y)),
            T=str(float(q * chi * (center + time) / (E * E.sqrt()))),
        )

    axes = []
    for factor in (100, 80, 120, 60):
        for s in (1, -1):
            point = [B(0), B(0)]
            point[k] = r * (s * factor) / 100
            x, y = project(c, point, 2)
            axes.append(seed(x, y, shift))
    ordinary = []
    for i in range(8):
        a = B.pi() * (2 * i + 1) / 8
        ordinary.append(seed(c["X"] + a.cos() / 20000, c["Y"] + a.sin() / 20000, B(0)))
    error = abs(shift) * 3 / 4
    model = interval(shift)
    return dict(
        q=q,
        chi=chi,
        mode=mode,
        j=j,
        sign=(1 if shift > 0 else -1),
        scale=SCALE,
        model=model,
        radius=interval(r),
        band=[interval(shift - error)[0], interval(shift + error)[1]],
        lower_percent=55,
        upper_percent=145,
        transverse_percent=65,
        exchange="opposite" if chi == 1 else "same",
        ordinary=ordinary,
        axis=axes,
        center=interval(center),
    )


def plan():
    c = coefficients()
    return dict(
        format="trisolaris.paired-protocol.v1",
        cpu_seconds=CAP,
        energy=-1,
        masses=["1", "0.7886", "0.4065"],
        exclusions=[12, 14, 22, 26, 38],
        inputs={str(p.relative_to(ROOT)): sha(p) for p in FILES},
        cases=[forecast(c, *args) for args in TARGETS],
    )


if __name__ == "__main__":
    print(json.dumps(plan(), indent=2))
