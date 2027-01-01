"""One-process arithmetic check for The order of syzygies in a thin virial annulus."""
from pathlib import Path
import runpy,sys
if not __debug__: raise RuntimeError('Assertions required')
root=Path(__file__).resolve().parent
for name in ['peak','no_repeat','polar_cap','azimuth']:
    file=root/(name+'.py')
    sys.argv=[str(file)]+(['400','400','4000'] if name=='azimuth' else [])
    print(name,flush=True)
    runpy.run_path(str(file),run_name='__main__')
