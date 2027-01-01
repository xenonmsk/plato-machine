"""Build docs/catalogue.svg from the two CSV tables with standard Python.

Run `python examples/plot_catalogue.py` from a checkout. Conversions to float
are used for drawing only. No trajectories or catalogue values are calculated.
"""

import csv
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
INK = "#172e43"
TEXT = "#405467"
AXIS = "#718496"
GRID = "#dce4ea"
BLUE = "#156395"
ORANGE = "#b84c13"


def read_table(name):
    with (ROOT / "data" / name).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def add(parent, tag, **attrs):
    return ET.SubElement(
        parent, tag, {key.replace("_", "-"): str(val) for key, val in attrs.items()}
    )


def label(parent, x, y, text, size=19, color=TEXT, anchor="middle", **attrs):
    add(
        parent,
        "text",
        x=x,
        y=y,
        fill=color,
        text_anchor=anchor,
        font_size=size,
        **attrs,
    ).text = text


def marker(parent, x, y, congruent, radius, title=None):
    if congruent:
        r = radius * 1.3
        d = f"M{x:.3f} {y - r:.3f} l{r} {r} -{r} {r} -{r} -{r} Z"
        point = add(parent, "path", d=d, fill=ORANGE)
    else:
        point = add(parent, "circle", cx=f"{x:.3f}", cy=f"{y:.3f}", r=radius, fill=BLUE)
    if title:
        add(point, "title").text = title


def axes(group, left, heading, subtitle, xticks, yticks, xlabel, ylabel):
    """Use equally spaced ticks, each specified by its printed label."""
    right = left + 484
    top, bottom = 108, 438
    label(group, left, 40, heading, 27, INK, "start", font_weight="bold")
    label(group, left, 71, subtitle, 20, TEXT, "start")
    for j, tick in enumerate(xticks):
        x = left + j * (right - left) / (len(xticks) - 1)
        if j:
            add(group, "path", d=f"M{x} {top}V{bottom}", stroke=GRID, fill="none")
        label(group, x, bottom + 28, tick)
    for j, tick in enumerate(yticks):
        y = bottom - j * (bottom - top) / (len(yticks) - 1)
        if j:
            add(group, "path", d=f"M{left} {y}H{right}", stroke=GRID, fill="none")
        label(group, left - 13, y + 6, tick, anchor="end")
    add(group, "path", d=f"M{left} {top}V{bottom}H{right}", stroke=AXIS, fill="none")
    label(group, (left + right) / 2, 504, xlabel, 21, INK)
    label(group, left - 82, 280, ylabel, 22, INK, font_style="italic")

    xmin, xmax = float(xticks[0]), float(xticks[-1])
    ymin, ymax = float(yticks[0]), float(yticks[-1])

    def position(x, y):
        if not (xmin <= x <= xmax and ymin <= y <= ymax):
            raise ValueError("Point outside the plotted range")
        return (
            left + (x - xmin) / (xmax - xmin) * (right - left),
            bottom - (y - ymin) / (ymax - ymin) * (bottom - top),
        )

    return position


def main():
    starts, orbits = read_table("starts.csv"), read_table("orbits.csv")
    if len(starts) != 165 or len(orbits) != 100:
        raise ValueError("The figure covers the 100-orbit catalogue")
    if [p for p in starts if p["phase"] == "0"] != orbits:
        raise ValueError("Mismatched representatives")
    expected = Counter(different_shapes=65, equal_by_reversal=35)
    if Counter(p["symmetry"] for p in orbits) != expected:
        raise ValueError("Unexpected symmetry counts")
    paired = [p["id"] for p in orbits if p["symmetry"] == "different_shapes"]
    if [p["id"] for p in starts if p["phase"] == "1/2"] != paired:
        raise ValueError("Unexpected half-period starts")

    svg = ET.Element(
        "svg",
        xmlns="http://www.w3.org/2000/svg",
        width="1248",
        height="624",
        viewBox="0 0 1248 624",
        role="img",
        **{"aria-labelledby": "heading summary"},
    )
    add(
        svg, "title", id="heading"
    ).text = "Normalized starts and periods of 100 equal-mass brake orbits"
    add(svg, "desc", id="summary").text = (
        "The 100 phase-zero starts and 65 distinct half-period starts occupy "
        "two narrow bands. Some markers overlap. The right panel plots "
        "scale-invariant period against the phase-zero x coordinate on a narrower "
        "scale. Circles mark 65 orbits with different brake shapes, diamonds "
        "35 with congruent shapes. All belong to one continuation family."
    )
    add(svg, "rect", width=1248, height=624, fill="white")
    fig = add(svg, "g", font_family="Arial, Helvetica, sans-serif")
    left = axes(
        fig,
        111,
        "165 normalized starts",
        "Third-body position at rest, longest side = 1",
        ["0.001", "0.002", "0.003", "0.004", "0.005"],
        ["0.30", "0.35", "0.40", "0.45", "0.50", "0.55"],
        "x",
        "y",
    )
    right = axes(
        fig,
        716,
        "100 orbits in one family",
        "Scale-invariant period, one point per orbit",
        ["0.0012", "0.0016", "0.0020", "0.0024", "0.0028"],
        ["0", "1000", "2000", "3000", "4000"],
        "x at phase 0",
        "T*",
    )
    for rows, position, field, size in [
        (starts, left, "y", 3.5),
        (orbits, right, "T_star", 5),
    ]:
        dots = add(fig, "g", id=field, stroke="white", stroke_width="0.8")
        for point in rows:
            x, y = position(float(point["x"]), float(point[field]))
            marker(
                dots,
                x,
                y,
                point["symmetry"] == "equal_by_reversal",
                size,
                f"Row {point['row']} · {point['id']} · phase {point['phase']}",
            )

    for x, y, text in [(144, 298, "100 at phase 0"), (398, 263, "65 at phase 1/2")]:
        label(fig, x, y, text, 19, TEXT, "start")
    add(
        fig,
        "path",
        d="M225 307V319L241 335 M484 239V206L469 187",
        stroke=AXIS,
        stroke_width=1.3,
        fill="none",
    )
    marker(fig, 238, 552, False, 6)
    label(fig, 253, 559, "Distinct brake shapes (65 orbits)", 20, INK, "start")
    marker(fig, 651, 552, True, 6)
    label(fig, 666, 559, "Congruent brake shapes (35 orbits)", 20, INK, "start")
    label(
        fig, 624, 603,
        "Plato machine (by Konstantin Maltsev) · AI assistance · Astra 6.2 / Astra 6.3 / Sol 6.2",
        16, TEXT, "middle",
    )
    ET.indent(svg)
    target = ROOT / "docs" / "catalogue.svg"
    target.write_bytes(ET.tostring(svg, encoding="utf-8") + b"\n")


if __name__ == "__main__":
    main()
