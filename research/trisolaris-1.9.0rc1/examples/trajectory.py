"""Reconstruct a brake orbit from catalogue nodes or a numerical shooting candidate."""

import argparse
import csv
import gzip
import json
import math
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

DATA = Path(__file__).resolve().parents[1] / "data"


def initial(node, energy, side):
    a, b, u, v = node[:4]
    w = -(2 * a + b) * v / (a + 2 * b)
    potential = 1 / (b - a) - 1 / (2 * a + b) + 1 / (a + 2 * b)
    x = (math.sqrt(4 * (energy + potential) - 3 * u * u - 4 * (v * v + v * w + w * w)) - u) / 2
    if side:
        a, b, u, v, x, w = -b, -a, x, w, u, v
    return np.array([a, b, -a - b, complex(u, v), complex(x, w), complex(-u - x, -v - w)])


def rhs(_, y):
    q = y[:3]
    diff = q[None, :] - q[:, None]
    distances = abs(diff)
    np.fill_diagonal(distances, 1.0)
    return np.r_[y[3:], (diff / distances**3).sum(axis=1)]


def flights(nodes, energy, *, relative=False):
    """Integrate every arc separately. Undo local reversals and align base vectors."""
    last = None
    elapsed = 0.0
    for i, node in enumerate(nodes):
        for side, duration in enumerate(node[4:]):
            start = initial(node, energy, side)
            if relative:
                from trisolaris.diagnostics import _relative_rhs

                q, v = start[:3], start[3:]
                start = np.r_[start, 0j, np.roll(q, -1) - q, np.roll(v, -1) - v]
            arc = solve_ivp(
                _relative_rhs if relative else rhs,
                (0, duration),
                start,
                method="DOP853",
                rtol=2.5e-14 if relative else 3e-13,
                atol=3e-16 if relative else 2e-15,
            )
            if not arc.success:
                raise ArithmeticError(arc.message)
            times = arc.t
            states = arc.y[:6].T.copy()
            if side == 0:
                states = states[::-1]
                times = duration - times[::-1]
                states[:, 3:] *= -1
            if (i + side) % 2:
                states = -states[:, [1, 0, 2, 4, 3, 5]]
            if last is not None:
                ratio = (last[1] - last[0]) / (states[0, 1] - states[0, 0])
                states *= ratio / abs(ratio)
                if abs(states[0] - last).max() > 1e-6:
                    raise ArithmeticError("Mismatched arc")
                times = times[1:]
                states = states[1:]
            yield times + elapsed, states
            elapsed += duration
            last = states[-1]


def half_period(sol):
    scale = 1 << sol["levels"][-1]["bits"]
    energy = sol["base"]["E"] / (1 << 197)
    nodes = ([x / scale for x in raw] for raw in sol["levels"][-1]["adjusted"])
    for times, states in flights(nodes, energy):
        yield times, states[:, :3]


def candidate(path, row, sample_path):
    from trisolaris import verify_orbit
    from trisolaris.cli import _records

    source = next((r for i, r in enumerate(_records(path), 1) if i == row), None)
    if not source or "arcs" not in source:
        raise ValueError("Expected a shooting candidate at the selected row")
    report = verify_orbit(source)
    if not report["passed"]:
        raise ValueError(f"Numerical checks failed: {report['reasons']}")
    nodes = np.array(source["arcs"], dtype=float)
    times, states = zip(*flights(nodes, float(source["energy"]), relative=True))
    t = np.concatenate(times)
    y = np.vstack(states)
    if sample_path:
        # Sample the adaptive mesh more densely near encounters. The endpoint
        # velocities are set to the two declared brakes and checked by reintegration.
        def pairs(z):
            return np.column_stack([z.real, z.imag]).tolist()

        # Near a very close encounter an ulp of absolute time can change a
        # velocity substantially. Put restart points on the shoulders of the
        # encounter. Plot and CSV still include all accepted integration steps.
        scale = -float(source["energy"])
        spacing = math.ulp(float(t[-1])) * scale**1.5
        cutoff = math.sqrt(32 * spacing / 1e-8)
        q = y[:, :3]
        distances = np.min(abs(q - np.roll(q, 1, axis=1)), axis=1) * scale
        samples = []
        for i in [*range(0, len(t) - 1, 24), len(t) - 1]:
            if i not in (0, len(t) - 1) and distances[i] < cutoff:
                continue
            v = np.zeros(3, complex) if i in (0, len(t) - 1) else y[i, 3:]
            samples.append(dict(t=float(t[i]), q=pairs(y[i, :3]), v=pairs(v)))
        result = dict(T=float(2 * t[-1]), samples=samples)
        report = verify_orbit(result)
        if not report["passed"]:
            raise ArithmeticError(f"Sample reintegration failed: {report['reasons']}")
        with sample_path.open("x", encoding="utf-8") as f:
            print(json.dumps(result, allow_nan=False), file=f)
    return {"id": f"sample {row}"}, t, y[:, :3]


def reconstruct(row):
    with (DATA / "orbits.csv").open() as f:
        item = next(r for r in csv.DictReader(f) if int(r["row"]) == row)
    with gzip.open(DATA / "solutions" / (item["id"] + ".json.gz")) as f:
        solution = json.load(f)
    times, positions = zip(*half_period(solution))
    t = np.concatenate(times)
    q = np.vstack(positions)
    q = q[:, [int(k) - 1 for k in item["body_order"].split("-")]]
    base = q[0, 1] - q[0, 0]
    q = (q - (q[0, 0] + q[0, 1]) / 2) / base
    if item["reflect_y"] == "1":
        q = q.conjugate()
    t /= abs(base) ** 1.5
    if (
        abs(q[0, 2] - complex(float(item["x"]), float(item["y"]))) > 1e-7
        or abs(2 * t[-1] / float(item["T_free"]) - 1) > 1e-7
    ):
        raise ArithmeticError("Normalized start disagrees with the catalogue")
    # The opposite brake is normalized independently in the catalogue.
    table = json.loads((DATA / "intervals.json").read_bytes())
    opposite = table["orbits"][row - 1]["phases"][1]
    pos = {int(i): z for i, z in zip(item["body_order"].split("-"), q[-1])}
    a, b, c = [pos[i] for i in opposite["body_order"]]
    vertex = (c - (a + b) / 2) / (b - a)
    if bool(opposite["reflect_y"]) != bool(int(item["reflect_y"])):
        vertex = vertex.conjugate()
    expected = complex(float(opposite["x"]["rounded"]), float(opposite["y"]["rounded"]))
    if abs(vertex - expected) > 1e-7:
        raise ArithmeticError("Opposite brake disagrees with the catalogue")
    return item, t, q


def plot(path, item, t, q):
    svg = ET.Element(
        "svg",
        xmlns="http://www.w3.org/2000/svg",
        width="1260",
        height="510",
        viewBox="0 0 1260 510",
        role="img",
    )
    ET.SubElement(svg, "title").text = f"Half-period paths of {item['id']} at equal scale"

    def add(tag, **kw):
        return ET.SubElement(svg, tag, {k.replace("_", "-"): str(v) for k, v in kw.items()})

    def label(x, y, text, size=20, fill="#172e43", **kw):
        add(
            "text",
            x=x,
            y=y,
            font_family="Arial, Helvetica, sans-serif",
            font_size=size,
            fill=fill,
            **kw,
        ).text = text

    add("rect", width=1260, height=510, fill="white")
    colors = ["#156395", "#b84c13", "#007669"]
    spread = max(np.ptp(q.real), np.ptp(q.imag))
    center = complex((q.real.min() + q.real.max()) / 2, (q.imag.min() + q.imag.max()) / 2)
    scaled = (q - center) * 344 / spread
    label(33, 36, f"Orbit {item['id']}", 26, font_weight="bold")
    label(277, 36, "From rest to the next simultaneous stop", 21)
    for x, fill, word in [(920, "#172e43", "start"), (1055, "white", "half-period")]:
        add("circle", cx=x, cy=28, r=6, stroke="#172e43", stroke_width=2.5, fill=fill)
        label(x + 15, 35, word, 19)
    for i, color in enumerate(colors):
        left = 420 * i
        cx = left + 210
        if i:
            add("path", d=f"M{left} 74v376", stroke="#dce4ea")
        for j in [k for k in range(3) if k != i] + [i]:
            pts = scaled[:, j]
            # Cull visually coincident samples without moving any retained point.
            keep = [pts[0]]
            for z in pts[1:]:
                if abs(z - keep[-1]) > 1.25:
                    keep.append(z)
            keep.append(pts[-1])
            d = "M" + " ".join(f"{cx + z.real:.2f},{247 - z.imag:.2f}" for z in keep)
            add(
                "path",
                d=d,
                fill="none",
                stroke=color if i == j else "#e2e9ee",
                stroke_width=1.9 if i == j else 1,
                stroke_linejoin="round",
            )
        for z, fill in [(scaled[0, i], color), (scaled[-1, i], "white")]:
            add(
                "circle",
                cx=cx + z.real,
                cy=247 - z.imag,
                r=5.5,
                fill=fill,
                stroke=color,
                stroke_width=2.8,
            )
        label(
            cx, 452, f"Body {i + 1}", 21, fill=color, text_anchor="middle", font_weight="bold"
        )
    label(
        630,
        490,
        "Plato machine (by Konstantin Maltsev) · AI assistance · Astra 6.2 / Astra 6.3 / Sol 6.2",
        16,
        "#405467",
        text_anchor="middle",
    )
    with path.open("xb") as f:
        f.write(ET.tostring(svg, encoding="utf-8") + b"\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(
        description=__doc__, epilog="AI assistance · Astra 6.2 / Astra 6.3 / Sol 6.2"
    )
    ap.add_argument("row", type=int, help="One-based row in the catalogue or candidate file.")
    ap.add_argument("--candidate", type=Path, help="Use shooting records in JSON or JSONL.")
    ap.add_argument(
        "--samples", type=Path, help="Save checked Cartesian states for a candidate."
    )
    ap.add_argument("--svg", type=Path)
    ap.add_argument(
        "--csv", type=Path, help="Full period, with the second half obtained by reversal."
    )
    args = ap.parse_args()
    if args.row < 1 or not (args.svg or args.csv or args.samples):
        ap.error("Choose a positive row and --svg, --csv or --samples.")
    if args.candidate:
        try:
            item, t, q = candidate(args.candidate, args.row, args.samples)
        except (ValueError, ArithmeticError, OSError) as exc:
            ap.error(str(exc))
    else:
        if args.row > 100 or args.samples:
            ap.error("Choose row 1–100 or supply --candidate.")
        item, t, q = reconstruct(args.row)
    if args.svg:
        plot(args.svg, item, t, q)
    if args.csv:
        with args.csv.open("x", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["time", "x1", "y1", "x2", "y2", "x3", "y3"])
            for elapsed, state in zip(
                np.r_[t, 2 * t[-1] - t[-2::-1]], np.concatenate((q, q[-2::-1]))
            ):
                writer.writerow([elapsed, *[val for z in state for val in (z.real, z.imag)]])
