"""Generate or check the static elliptic-index figure from the mass receipts."""

import argparse
import json
import re
from fractions import Fraction as Q
from html import escape
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
START = "<!-- begin elliptic data -->"
END = "<!-- end elliptic data -->"


def table():
    lines = []
    for path in sorted((ROOT / "verification/arb_mass/examples/proofs").glob("S*.json")):
        data = json.loads(path.read_bytes())
        s = data["arithmetic"]["spectrum"]
        if s["classification"] != "simple_elliptic":
            continue
        first, second = s["reciprocal_indices"]
        a, b = map(Q, first)
        c, d = map(Q, second)
        if not (
            -2 < a <= b < c <= d < 2
            and s["nonresonant_through"] >= 4
            and re.fullmatch("S[1-9][0-9]*", path.stem)
        ):
            raise ValueError(path)
        masses = ", ".join(escape(v) for v in data["release"]["masses"])
        midpoints = [(a + b) / 2, (c + d) / 2]
        x, y = [float(25 * (z + 2)) for z in midpoints]
        lo, hi = [f"{float(z):+.4f}".replace("-", "−") for z in midpoints]
        lines.append(f"""        <div class="index-row">
          <a href="../verification/arb_mass/examples/proofs/{path.name}">{path.stem}</a>
          <span class="mass-list">{masses}</span>
          <span class="index-track" aria-hidden="true" style="--first:{x:.4f}%;--second:{y:.4f}%"></span>
          <span class="indices">{lo} &nbsp; {hi}</span>
        </div>""")
    if len(lines) != 7:
        raise ValueError("missing mass receipts")
    return START + "\n" + "\n".join(lines) + "\n        " + END


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    target = ROOT / "site/index.html"
    text = target.read_text()
    if text.count(START) != 1 or text.count(END) != 1:
        raise ValueError("expected a single table")
    updated = text.split(START)[0] + table() + text.split(END)[1]
    if args.write:
        target.write_text(updated)
    elif updated != text:
        raise SystemExit("Elliptic-index figure is stale")
    print("Elliptic figure matches the stored receipts.")
