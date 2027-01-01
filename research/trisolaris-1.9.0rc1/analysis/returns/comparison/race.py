"""Measure deterministic S2 search proposals under equal single-worker CPU caps."""

import argparse
import hashlib
import json
import os
import platform
import subprocess
import sys
import time
from decimal import Decimal as D
from decimal import getcontext
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
RETURNS = HERE.parent
sys.path[:0] = [str(RETURNS / "numerical"), str(RETURNS)]
from direct import PLAN, ROOT, attempt, clock, cpu  # noqa: E402
from s2shoot import CREDIT, binding, require  # noqa: E402

CAP = 42
ARMS = ("ordinary", "forecast", "adaptive")
SIDES = ("positive", "negative")
PROTOCOL = HERE / "protocol.md"


def sha(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def pin():
    plan = json.loads(PLAN.read_bytes())
    root = RETURNS.parents[1]
    for path, expected in plan["source"].items():
        require(sha(root / path) == expected, "changed parent input")
    files = [PLAN, HERE / "race.py", PROTOCOL, RETURNS / "forecast.py"]
    files.extend(
        RETURNS / "numerical" / name
        for name in (
            "s2shoot.py",
            "direct.py",
            "build.sh",
            "integrate.cpp",
            "build/float",
            "build/middle",
        )
    )
    for folder in ("normal_form", "arb_mass", "arb_jet"):
        files.extend(sorted((root / "verification" / folder).glob("*.py")))
    return {str(f.relative_to(root)): sha(f) for f in files}


def save(p, row):
    with p.open("x") as out:
        print(json.dumps(row, indent=2, default=str, allow_nan=False), file=out)


def radical(n, b):
    p, d = 0, 1
    while n:
        n, k = divmod(n, b)
        p = p * b + k
        d *= b
    return D(p) / d


def midpoint(row):
    x = sum(map(Q, row)) / 2
    return D(x.numerator) / D(x.denominator)


class Proposals:
    def __init__(self, q, arm, plan):
        self.q, self.arm = q, arm
        self.m = [
            [D(sum(c)) / (2 * plan["matrix_scale"]) for c in row]
            for row in plan["modal_matrix"]
        ]
        d = json.loads(ROOT.read_bytes())["arithmetic"]
        self.x, self.y = [midpoint(d["root_box"][k]) for k in ("x", "y")]
        self.T = midpoint(d["T_star"]) * q / 2
        self.cur = {side: 1 for side in SIDES}
        self.plan = next(r for r in plan["table"] if r["q"] == q)
        self.pos = {side: 0 for side in SIDES}
        self.retry = {side: False for side in SIDES}

    def position(self, x, y):
        return tuple(a * (x - self.x) + b * (y - self.y) for a, b in self.m)

    def time_seed(self, x, y, dt=0):
        energy = binding(x, y)
        return {"x": str(x), "y": str(y), "T": str((self.T + dt) / (energy * energy.sqrt()))}

    def random_start(self, side):
        (a, b), (c, d) = self.m
        det = a * d - b * c
        while True:
            i = self.cur[side]
            self.cur[side] += 1
            r = D("0.000001") * D(1500) ** radical(i, 2)
            w = radical(i, 3) * 2 - 1
            if side == "positive":
                u, v = r * (1 if radical(i, 5) < D("0.5") else -1), w * r / 2
            else:
                # Sample the complementary segments of the unit square boundary.
                if abs(w) < D("0.685"):
                    u, v = w * r / D("0.685"), r * (1 if radical(i, 5) < D("0.5") else -1)
                else:
                    u = r * (1 if radical(i, 5) < D("0.5") else -1)
                    v = (
                        (1 if w > 0 else -1)
                        * r
                        * (D(".54") + D(".46") * (abs(w) - D(".685")) / D(".315"))
                    )
            return self.time_seed(
                self.x + (u * d - v * b) / det, self.y + (v * a - u * c) / det
            ), [i, 0]

    def next(self, side):
        if self.arm == "ordinary":
            return self.random_start(side)
        block = self.plan[side]
        i = self.pos[side]
        lap, k = divmod(i, 8)
        seed = block["seeds"][k]
        retry = self.retry[side]
        if not lap and not retry:
            return seed, [i, 0]
        scale = D(2) ** (-D(lap) / 4)
        if retry:
            scale *= D("0.65")
        x = self.x + scale * (D(seed["x"]) - self.x)
        y = self.y + scale * (D(seed["y"]) - self.y)
        dt = scale**4 * self.q * midpoint(block["model_shift"]) / block["scale"]
        return self.time_seed(x, y, dt), [i, int(retry)]

    def feedback(self, side, hit):
        if self.arm == "adaptive" and not self.retry[side] and not hit:
            self.retry[side] = True
        else:
            self.retry[side] = False
            self.pos[side] += 1


def worker(q, arm, mode, folder):
    getcontext().prec = 100
    start, wall = cpu(), time.monotonic()
    if arm == "ordinary":
        plan = json.loads(PLAN.read_bytes())
    else:
        from forecast import forecast

        plan = forecast()
        require(plan == json.loads(PLAN.read_bytes()), "recomputed plan differs")
    propose = Proposals(q, arm, plan)
    score = clock(plan)
    ready, ready_wall = cpu(), time.monotonic()
    base = start if mode == "cold" else ready
    origin = wall if mode == "cold" else ready_wall
    records = []
    with (folder / "attempts.jsonl").open("x", buffering=1) as out:
        while cpu() - base < CAP:
            n = len(records)
            side = SIDES[n % 2]
            seed, proposal = propose.next(side)
            u, v = propose.position(D(seed["x"]), D(seed["y"]))
            require(D("0.000001") < max(abs(u), abs(v)) < D("0.0015"), "starting box")
            rec = dict(
                index=n,
                side=side,
                seed=seed,
                proposal=proposal,
                history=[],
                status="unresolved",
                hit=False,
            )
            try:
                z, fr = attempt(seed, q, "middle", rec)
                rec.update(score(z, q, fr))
                rec["status"] = "numerical"
                require(rec["residual"] < D("1e-15"), "event residual")
                rec["hit"] = (
                    rec["zone"] == side
                    and rec["same_word"]
                    and (
                        rec["shift"] > D("1e-13")
                        if side == "positive"
                        else rec["shift"] < D("-1e-13")
                    )
                )
            except (ArithmeticError, ValueError) as exc:
                rec.update(reason=str(exc), status="unresolved")
            propose.feedback(side, rec["hit"])
            rec.update(cpu=cpu() - base, elapsed=time.monotonic() - origin)
            rec["in_budget"] = rec["cpu"] <= CAP
            print(json.dumps(rec, default=str, allow_nan=False), file=out)
            records.append(rec)
    save(
        folder / "run.json",
        dict(
            arm=arm,
            q=q,
            mode=mode,
            cap=CAP,
            model_and_setup_cpu=ready - start,
            model_and_setup_wall=ready_wall - wall,
            cpu=cpu() - base,
            wall=time.monotonic() - origin,
            credit=CREDIT,
        ),
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("--worker", nargs=3)
    opt = p.parse_args()
    folder = opt.directory.resolve()
    if opt.worker:
        mode, q, arm = opt.worker
        worker(int(q), arm, mode, folder)
        return
    folder.mkdir()
    hashes = pin()
    save(folder / "inputs.json", hashes)
    order = [
        (m, str(q), a)
        for m in ("cold", "warm")
        for q in (14, 22)
        for a in (ARMS if (m == "cold") == (q == 14) else ARMS[::-1])
    ]
    meta = dict(
        orders=order,
        cap=CAP,
        time=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        machine=platform.platform(),
        python=platform.python_version(),
        inputs=sha(folder / "inputs.json"),
    )
    save(folder / "before.json", meta)
    lock = sha(folder / "before.json")
    print("Frozen protocol", lock, flush=True)
    for i, run in enumerate(order):
        name = "-".join(run)
        target = folder / name
        target.mkdir()
        subprocess.run(
            [sys.executable, "-B", __file__, str(target), "--worker", *run],
            env={
                **os.environ,
                "OPENBLAS_NUM_THREADS": "1",
                "OMP_NUM_THREADS": "1",
                "VECLIB_MAXIMUM_THREADS": "1",
            },
            check=True,
        )
        require(pin() == hashes and sha(folder / "before.json") == lock, "protocol drift")
        print(i + 1, name, "done", flush=True)


if __name__ == "__main__":
    main()
