"""Reconstruct the recorded calculations. No fresh integration is performed."""
import argparse
import hashlib
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
RECORDS = Path("encounters/records")


def authenticate():
    checked = set()
    for line in (ROOT / "SHA256SUMS").read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        file = ROOT / name
        if name in checked or not re.fullmatch("[0-9a-f]{64}", digest):
            raise ValueError(f"Duplicate entry or invalid digest for {name}")
        if file.resolve() != file or ROOT not in file.resolve().parents:
            raise ValueError(f"Invalid manifest path {name}")
        if hashlib.sha256(file.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Digest mismatch for {name}")
        checked.add(name)
    required = {"atlas/verify.py", "encounters/verify.py", "check.py", "LICENSE"}
    if not required <= checked:
        raise ValueError("Missing release files")
    print(f"Checked {len(checked)} file digests", flush=True)


def run(name, *args):
    subprocess.run([sys.executable, "-B", name, *args], cwd=ROOT, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--files-only", action="store_true")
    opt = parser.parse_args()
    authenticate()
    if opt.files_only:
        return
    run("atlas/verify.py")
    run("encounters/verify.py")
    first = RECORDS / "S0385_8_7_-1.receipt.json"
    last = RECORDS / "S0417_8_7_1.receipt.json"
    run("encounters/packets.py", first, last)
    run("encounters/arc_events.py", last, "--read")
    run("encounters/count.py")
    print("Stored record checks passed. To integrate a chain use --replay on its verifier.")


if __name__ == "__main__":
    main()
