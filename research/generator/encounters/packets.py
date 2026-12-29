"""Rebuild the interval contraction from every native arc reply, or repeat it."""
from pathlib import Path
import gzip,json,sys,os,hashlib
W=Path(__file__).resolve().parent
sys.path.insert(0,str(W.parent/'verification/arb_chain'))
import chain,evidence,prove
from chain import ensure,ctx,read

def digest(data):return hashlib.sha256(data).hexdigest()

def proof(path):
    p=prove.parse(path.read_bytes())
    ensure(p['format']=='trisolaris.chain-replay.v1' and p['backend']=='arb-scaled','format')
    return p

def get_input(receipt):
    return receipt.with_name(receipt.name.removesuffix('.receipt.json')+'.jsonl')

def packet_path(receipt):
    return receipt.with_name(receipt.name.removesuffix('.receipt.json')+'.packets.json.gz')

def validate(path,obj):
    expected=proof(path)
    rec,raw,legacy=prove.evidence(get_input(path))
    ensure(not legacy and expected['input_sha256']==digest(raw),'candidate binding')
    ensure(obj['format']=='physical-arc-outputs-1' and obj['receipt']==digest(path.read_bytes()),'receipt')
    packets=iter(obj['packets'])
    def playback(line):
        entry=next(packets)
        ensure(line.startswith('proof '),'unexpected numerical pass')
        expected_request=(expected['native_sha256']+'\n'+line).encode()
        ensure(entry['request']==digest(expected_request),'changed physical request')
        ensure(entry['response']==digest(entry['raw'].encode()),'changed physical response')
        return entry['raw']
    w=expected['witness']
    cfg=w['profile'];expo=w['radius_exponent']
    ensure(96<=cfg[0]<=640 and 8<=cfg[2]<=cfg[1]<=110 and .005<=cfg[3]<=.15 and 32<=expo<=225,'unsafe profile')
    ensure(w['precision']==352 and 1<=len(w['center'])<=512,'wrong precision or dimensions')
    ctx.prec=w['precision']
    nodes=[list(map(read,row))for row in w['center']]
    old=chain.invoke
    try:
        chain.invoke=playback
        new=chain.enclose(nodes,read(w['energy']),tuple(cfg),expo,1,balanced=True)
    finally:chain.invoke=old
    ensure(next(packets,None)is None,'unused reply')
    ensure(new==w and evidence.inspect(new,rec)==expected['link'],'different witness')
    return dict(id=rec['id'],physical_packets=len(w['legs']),status='identical_from_saved_enclosures',
        witness_sha256=obj['receipt'],packet_steps=sum(t['steps']for t in w['legs']))

def verify(path):
    obj=prove.parse(gzip.decompress(packet_path(path).read_bytes()))
    outcome=validate(path,obj)
    for key in ('request','response'):
        row=obj['packets'][0];value=row[key]
        row[key]='0'*64
        try:validate(path,obj)
        except ValueError:pass
        else:raise AssertionError('negative control passed')
        finally:row[key]=value
    print(json.dumps(outcome,sort_keys=True),flush=True)

if __name__=='__main__':
    if len(sys.argv)<2:
        raise SystemExit('Provide receipt paths')
    else:
        for arg in sys.argv[1:]:verify(Path(arg))
