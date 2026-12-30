"""Check the bytes of this edition and repeat the three numerical comparisons."""
from pathlib import Path
import hashlib
import subprocess
import sys

if not __debug__ or not sys.flags.isolated or not sys.dont_write_bytecode:
    raise SystemExit('Run with python3 -IB verify.py')
if sys.version_info < (3,10):
    raise SystemExit('Python 3.10 or later is required.')

root=Path(__file__).resolve().parent
seen=set()
for line in (root/'SHA256SUMS').read_text(encoding='utf-8').splitlines():
    digest,path=line.split('  ',1)
    name=root/path
    assert name.resolve()==name and root in name.parents
    assert name.is_file() and name not in seen
    assert hashlib.sha256(name.read_bytes()).hexdigest()==digest,path
    seen.add(name)
sources={f for f in root.rglob('*') if f.is_file() and
         not f.is_relative_to(root/'shooting'/'solver'/'build') and
         f!=root/'SHA256SUMS'}
assert sources==seen, 'use a clean copy of the paper directory'
print('Checked',len(seen),'edition files.',flush=True)
for cmd in [
    ['fourier/census.py'],
    ['shooting/radial.py'],
    ['shooting/replay.py'],
    ['fourier/crosscheck.py','--shooting'],
]:
    subprocess.run([sys.executable,'-IB',*cmd],cwd=root,check=True)
print('All finite checks passed. These tests do not verify the analytical deductions.')
