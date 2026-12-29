"""Audit every syzygy of an enclosed shooting chain using physical Picard tubes."""
import gzip, json, os, sys, subprocess
from pathlib import Path
from fractions import Fraction as Q
W=Path(__file__).resolve().parent
OLD=W.parent/'verification/arb_chain'
NEW=W.parent/'verification/events'
EXE=NEW/'leg'
sys.path.insert(0,str(OLD))
import chain,prove,evidence
from chain import ensure,read,ctx
def note(*a):
    print(*a,flush=True)


def replace(s,before,after):
    ensure(s.count(before)==1,before)
    return s.replace(before,after)
def build():
    NEW.mkdir(exist_ok=True)
    s=(OLD/'series.hpp').read_text()
    s=replace(s,'    State box;\n    if (rigorous)', '    State box, event_tube;\n    if (rigorous)')
    s=replace(s,'      orbit.guard(geom, z);','      orbit.guard(geom, z);event_tube=z;')
    s=replace(s,'  }\n};\ninline Flight integrate', '''    if(rigorous)event_audit::observer().step(box,event_tube,orbit.range(),h);
  }
};
inline Flight integrate''')
    s=replace(s,'  orbit.guard(terminal, f.box);','  orbit.guard(terminal, f.box);event_audit::observer().end(f.box);')
    (NEW/'series.hpp').write_text(s)
    src=replace((OLD/'leg.cpp').read_text(),'#include "series.hpp"','#include "arc_events.hpp"\n#include "series.hpp"')
    (NEW/'leg.cpp').write_text(src)
    args=['-std=c++17','-Xclang','-fexperimental-max-bitint-width=768','-O3','-fno-fast-math',
       '-ffp-contract=off','-DTRISOLARIS_DIAGONALS','-I'+str(W),'-I'+str(OLD),
       '-I'+os.environ['FLINT_PREFIX']+'/include','-L'+os.environ['FLINT_PREFIX']+'/lib',
       str(NEW/'leg.cpp'),'-lflint','-lmpfr','-lgmp','-o',str(EXE)]
    subprocess.run([os.environ.get('CXX','clang++'),*args],check=True)
    note('instrumented native',prove.fingerprint(EXE.read_bytes()))

def dyad(tokens):
    val=chain.unpack(' '.join(tokens))
    ensure(val.is_finite(),'observer field')
    return evidence.exact(chain.dy(val.lower())),evidence.exact(chain.dy(val.upper()))

def parse(text):
    rows=text.splitlines()
    ensure(len(rows)>=2,'no departure')
    tag,sgn,*s=rows[0].split()
    ensure(tag=='base'and int(sgn)in (-1,1) and dyad(s)[0]>0,'Euler departure')
    out=dict(launch=int(sgn),departure_min=str(dyad(s)[0]),steps=[],word='')
    last=0;direction=int(sgn);previous=Q(0)
    for row in rows[1:-1]:
        name,k,label,sign,*a=row.split()
        ensure(name=='cross' and int(k)>last and label in ('1','2','3') and
              int(sign)==-direction and len(a)==16,'crossing record')
        t0,t1,slope,margin=(dyad(a[i:i+4])for i in range(0,16,4))
        ensure(t1[1]>t0[0]>previous and slope[0]>0 and margin[0]>0,'crossing order')
        last=int(k);direction=int(sign);previous=t1[1]
        out['word']+=label
        out['steps'].append(dict(step=last,time=[str(t0[0]),str(t1[1])],
             slope_min=str(slope[0]),middle_margin_min=str(margin[0])))
    tag,n,ambiguous,end=rows[-1].split()
    ensure(tag=='done'and int(n)>=last and int(end)==direction,'terminal area')
    out.update(terminal=direction,count=int(n),evaluated=int(ambiguous))
    return out

def summary(legs):
    exchange=str.maketrans('12','21')
    parts=[]
    for j in range(len(legs)//2):
        a,b=legs[2*j:2*j+2]
        ensure(a['launch']==b['launch'],'reversal mismatch')
        if j:ensure(legs[2*j-1]['terminal']==a['terminal'],'joint orientation')
        # Restore the physical labels. Left flights run backwards in the
        # first half. The Euler centre contributes its middle body once.
        left=a['word'][::-1];right=b['word']
        if j%2:left=left.translate(exchange)
        else:right=right.translate(exchange)
        parts.append(left+'3'+right)
    half=''.join(parts)
    return half+half[::-1]

def run(path,folder,stored=None):
    raw=path.read_bytes()
    obj=prove.parse(raw)
    w=obj['witness'];ctx.prec=w['precision']
    label=path.name.removesuffix('.receipt.json')
    item,data,legacy=prove.evidence(path.with_name(label+'.jsonl'))
    ensure(not legacy and prove.fingerprint(data)==obj['input_sha256'],'candidate')
    observed=[]
    expected=None
    packet=path.with_name(label+'.packets.json.gz')
    if packet.exists():expected=prove.parse(gzip.decompress(packet.read_bytes()))['packets']
    failed=False
    def invoke(line):
        nonlocal failed
        if failed:raise ValueError('earlier leg failed')
        try:
            i=len(observed)
            if stored is not None:
                saved=stored['packets'][i]
                reply=saved['reply'];tags=saved['tags']
                ensure(saved['request']==prove.fingerprint(line.encode()),'request')
            else:
                p=subprocess.run([EXE],input=line+'\n',text=True,capture_output=True)
                ensure(p.returncode==0,'leg %d: '%i+p.stderr[-180:])
                reply=p.stdout;tags=p.stderr
            if expected is not None:ensure(expected[i]['raw']==reply,'changed native enclosure')
            leg=parse(tags)
            ensure(leg['count']==w['legs'][i]['steps'],'step count')
            observed.append(dict(request=prove.fingerprint(line.encode()),reply=reply,tags=tags))
            if stored is None:
                note('leg',i,leg['word'])
                (folder/(str(i)+'.json')).write_text(json.dumps(observed[-1]))
            return reply
        except Exception:
            failed=True;raise
    X=[list(map(read,row))for row in w['center']]
    old=chain.invoke
    try:
        chain.invoke=invoke
        result=chain.enclose(X,read(w['energy']),tuple(w['profile']),w['radius_exponent'],1,balanced=True)
    finally:chain.invoke=old
    ensure(result==w and evidence.inspect(result,item)==obj['link'],'different witness after observation')
    legs=[parse(x['tags'])for x in observed]
    word=summary(legs)
    report=dict(id=label,word=word,len_full=len(word),agrees_with_samples=word==item['syzygy'],
          identical_prior_native_replies=expected is not None,legs=legs,receipt_sha256=prove.fingerprint(raw))
    result=dict(packets=observed,report=report)
    if stored is not None:ensure(result==stored,'readback differs')
    return result

if __name__=='__main__':
    if sys.argv[1]=='build':build();sys.exit()
    p=Path(sys.argv[1]);label=p.name.removesuffix('.receipt.json')
    out=p.with_name(label+'.events.json.gz')
    folder=NEW/label
    if len(sys.argv)>2 and sys.argv[2]=='--read':
        result=run(p,folder,prove.parse(gzip.decompress(out.read_bytes())))
    elif len(sys.argv)==3 and sys.argv[2]=='--replay':
        folder.mkdir(exist_ok=True)
        result=run(p,folder)
        ensure(result==prove.parse(gzip.decompress(out.read_bytes())),'observer replay differs')
    elif len(sys.argv)==2 and not out.exists():
        folder.mkdir(exist_ok=True)
        result=run(p,folder)
        with out.open('xb')as f:
            f.write(gzip.compress(json.dumps(result,sort_keys=True,separators=(',',':')).encode(),mtime=0))
    else:
        raise SystemExit('Use --read or --replay for an existing record')
    r=result['report']
    note('interval word',r['id'],r['len_full'],r['agrees_with_samples'])
