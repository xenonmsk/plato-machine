"""Replay all final profiles in order. Never reuse an earlier trajectory."""
from pathlib import Path
import subprocess,sys,json,os
root=Path(__file__).resolve().parent
os.chdir(root)
if not __debug__:raise SystemExit('enable assertions')
from validate import read
os.nice(15)
rows=Path('half.in').read_text().splitlines()
assert len(rows)==len(json.loads(Path('targets.json').read_text()))==22
for i,row in enumerate(rows):
 args=row.split()
 assert args[0]==str(i)
 fresh=subprocess.check_output([os.environ['EXE'],*args[1:]],timeout=180)
 assert fresh==Path('halves-data',str(i)).read_bytes(),i
 read(i)
