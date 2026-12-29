"""One-file driver using a user-supplied original Sofia Euler table."""
import argparse,hashlib,sys
from pathlib import Path
from regularized import FlightError,dump,generate_from_seed

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('table',type=Path)
    cli.add_argument('--row',type=int,choices=(388,417),default=417)
    opt=cli.parse_args()
    raw=opt.table.read_bytes()
    if hashlib.sha256(raw).hexdigest()!='e93d789a7c1dff2931ff2772754d4072d464704ec35cb9f466274bfc5d2977d3':
        cli.error('Expected the original euler_100_4860.txt')
    i=opt.row
    u,v,T=raw.splitlines()[i-1].decode('ascii').split()[:3]
    x=dict(id=f'S{i:04d}',vx=u,vy=v,T=T)
    m,k,period={417:(8,7,680.2149384486485),388:(11,9,915.1512405369382)}[i]
    try:
        generate_from_seed(x,m,k,ordinary=True)
    except FlightError as e:
        print(dump({'baseline':e.info}),file=sys.stderr)
        if e.info['reason']!='step_floor':raise
    else:
        raise ValueError('Ordinary path did not reproduce the lower step guard')
    shot=generate_from_seed(x,m,k,regularize_parent=(i==417))
    if abs(float(shot['Ts'])/period-1)>1.e-7:raise ValueError('Different return')
    out=dump(shot)
    print(dump(dict(status='numerical',id=shot['id'],sha256=hashlib.sha256(out.encode()).hexdigest())),file=sys.stderr)
    print(out)
