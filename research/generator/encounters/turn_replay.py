"""Recompute both interior endpoints of a recorded close pass."""
from pathlib import Path
from fractions import Fraction as Q
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"verification/arb_chain"))
import chain,prove,evidence
from chain import ensure,read,ctx
note=print

def pair(u,c):
    def at(j):
        return u[j+2] if c==0 else u[j] if c==1 else u[j+2]-u[j]
    return tuple(at(i) for i in (0,1,4,5))

def request(q,E,index,m,mode,cfg,radius,time):
    values=q[:]
    values[4+index%2]=time
    fields=chain.prepare(values,E,index,m,mode,tuple(cfg),radius)[0].split()
    fields[5]='0' # The two requested times must be interior and moving.
    return ' '.join(fields)

def bracket(p,target):
    raw=p.read_bytes()
    key=p.name.removesuffix('.receipt.json')
    candidate=p.with_name(key+'.jsonl')
    rec,x,legacy=prove.evidence(candidate)
    packet=prove.parse(raw)
    w=packet['witness'];ctx.prec=w['precision']
    ensure(packet['input_sha256']==prove.fingerprint(x) and evidence.inspect(w,rec)==packet['link'],'witness')
    ix=target["index"];c=target["omitted_body"]-1
    ensure(0<=ix<2*rec['m'] and c in range(3),'pair')
    q=list(map(read,w['center'][ix//2]))
    E=read(w['energy'])
    # This enclosure uses the validated posterior, never the rounded input nodes.
    R=read(w['post_radius'])
    times=target["times"]
    t0,t1=map(read,times)
    ensure(R<t0<t1 and t1+2*R<q[4+ix%2],'not strictly interior')
    rows=[]
    for j,t in enumerate((t0,t1)):
        line=request(q,E,ix,rec['m'],'proof',w['profile'],R,t)
        reply=chain.invoke(line)
        info=reply.splitlines()
        name,count=info[0].split()
        ensure(name=='proof' and int(count)>0 and len(info)==90,'bad reply')
        box=[chain.unpack(s)for s in info[9:17]]
        a,b,u,v=pair(box,c)
        r=(a*a+b*b).sqrt()
        speed=(u*u+v*v).sqrt()
        g=a*u+b*v
        ensure(r>0 and speed>0 and (g>0 if j else g<0),'turn not bracketed')
        ensure(chain.unpack(info[-1])>0,'physical clearance')
        rows.append(dict(steps=int(count),distance=chain.span(r),radial_product=chain.span(g),
              relative_speed=chain.span(speed),endpoint=[chain.span(x)for x in box],
              request_sha256=prove.fingerprint(line.encode()),reply_sha256=prove.fingerprint(reply.encode())))
        note('physical bound',j,count,float(r),float(g))
    hi=min(evidence.exact(r['distance'][1])for r in rows)
    lo=Q(packet['link']['minimum_distance_lower'])
    ensure(0<lo<hi,'impossible bounds')
    result=dict(id=key,witness_sha256=prove.fingerprint(raw),native_sha256=prove.fingerprint(chain.NATIVE.read_bytes()),
       index=ix,omitted_body=c+1,times=times,bracket=rows,global_lower=str(lo),upper=str(hi),
       unit_energy_upper=str(hi*(-evidence.exact(w['energy']))))
    ensure({k:v for k,v in result.items() if k!='native_sha256'}=={k:v for k,v in target.items() if k!='native_sha256'},'different bracket')
    note('Same native executable:',result['native_sha256']==target['native_sha256'])
    return result

if __name__=='__main__':
    p=Path(sys.argv[1])
    f=p.with_name(p.name.removesuffix('.receipt.json')+'.turn.json')
    result=bracket(p,prove.parse(f.read_bytes()))
    note(result['id'],float(Q(result['global_lower'])),float(Q(result['upper'])))
