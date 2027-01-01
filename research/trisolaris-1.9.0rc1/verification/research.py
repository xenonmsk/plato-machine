"""Check the stored research examples and regenerate their derived tables offline."""

import argparse
import json
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]


def run(script, *args):
    print("Checking", script, flush=True)
    subprocess.run([sys.executable, "-B", script, *args], cwd=ROOT, check=True)


def require(ok, what):
    if not ok:
        raise ValueError("Unexpected result in " + what)


def main():
    argparse.ArgumentParser(description=__doc__).parse_args()
    print("Stored flow and timing data assumed. No trajectory integration.", flush=True)
    run("atlas/verify.py")
    run("atlas/parents/verify.py")
    run("verification/arb_mass/audit.py")
    names = {"S" + str(i) for i in range(1, 8)}
    examples = ROOT / "verification/arb_mass/examples/proofs"
    controls = {"row17", "s01", "unequal", "target"}
    require({p.stem for p in examples.glob("*.json")} == names | controls, "example inventory")
    for name in names | controls:
        data = json.loads((examples / (name + ".json")).read_bytes())
        s = data["arithmetic"]["spectrum"]
        expected = "simple_elliptic" if name in names else "unstable"
        require(s["classification"] == expected and data["least_labelled_period"] is True, name)
        if name in names:
            require(s["nonresonant_through"] >= 4 and data["parameters"][-1] > 0, name)
    run("site/mass_table.py")
    run("verification/normal_form/panel.py")
    run("verification/normal_form/certify.py")
    run("verification/itineraries/first.py")
    run("verification/itineraries/periodic.py", "catalog")
    run("verification/mass_path/tests.py")
    run("verification/mass_path/secants.py")
    run("verification/mass_path/infer.py", "s01", "0.0026853656888", "0.42051392341346")
    run("analysis/families/moments.py")
    with TemporaryDirectory() as tmp:
        dest = Path(tmp)
        cells = ROOT / "verification/syzygies"
        run(
            "verification/syzygies/atlas.py",
            dest / "cells",
            "--read",
            cells / "enclosures.jsonl",
        )
        for name in ("branches.csv", "rays.csv", "events.csv"):
            require((cells / name).read_text() == (dest / "cells" / name).read_text(), name)
        run("analysis/families/report.py", "-o", dest / "periods")
        s = json.loads((dest / "periods/summary.json").read_bytes())
        require(
            s["A01"]["different_fraction"] == {"concordant": 4950}
            and s["atlas"]["different_fraction"] == {"concordant": 286}
            and s["atlas"]["equal_fraction"] == {"concordant": 18}
            and s["comparisons"] == 5254,
            "family comparisons",
        )
        require(
            any(
                t["bits"] == 20 and t["lower_bound"] == 315 for t in s["covering_lower_bounds"]
            ),
            "shape packing",
        )
    run("performance/inspect_run.py", "performance/m4")
    print("Stored examples and derived tables passed. No new existence or timing claims.")


if __name__ == "__main__":
    main()
