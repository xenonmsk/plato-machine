"""Deterministic teaching plates. Every input has a scope and a public source."""
from pathlib import Path
from html import escape
from math import sin,cos,tau
import json
base=Path(__file__).resolve().parent/'docs'
registry=json.loads((base/'data/motifs.json').read_bytes())
def plate(key):
    row=registry[key];d=row['data']
    body=[]
    def line(points,kind='',width=1):
        seq=' '.join(f'{x:.2f},{y:.2f}' for x,y in points)
        body.append(f'<polyline points="{seq}" class="{kind}" stroke-width="{width}" pathLength="1"/>')
    def dot(x,y,on=False,r=3.4):
        body.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" class="{"blue" if on else ""}"/>')
    def text(x,y,s,kind=''):
        body.append(f'<text x="{x:.2f}" y="{y:.2f}" class="{kind}">{escape(str(s))}</text>')
    if key=='three-body-brake-infinity':
        paths=json.loads((base/'data/contour.json').read_text())['paths']
        for i,q in enumerate(paths):
            line([(185+2.1*x,121+2.1*y) for x,y in q],"traced"+(" blue" if i==0 else ""),1.25)
    if key in ['erdos-151','erdos-813']:
        pts=[(31+308*x,12+216*y) for x,y in d['points']]
        for i,j in d['edges']:
            line([pts[i],pts[j]],'light')
            line([pts[i],pts[j]],'traced blue' if j in d.get('forced',[]) else 'traced',1.85)
        for i,q in enumerate(pts):dot(*q,i in d.get('hit',[]),6)
    if key=='mse-3099983':
        for i in range(6):
            line([(22,15+42*i),(347,15+42*i)],'light')
            line([(22+i*65,15),(22+i*65,225)],'light')
        for i,r in enumerate(d['roots']):
            for j,val in enumerate(r):text(55+j*65,39+i*42, '×' if [i,j]==d['miss'] else val,'blue pulse' if [i,j]==d['miss'] else 'tiny')
        line([(27,104),(343,104)],'traced blue')
        line([(249,19),(249,220)],'traced blue')
    if key=='green-72':
        pt=lambda x,y:(80+30*x,225-30*y)
        for i in range(8):
            for j in range(8):dot(*pt(i,j),False,1)
        for i,j in d['points']:dot(*pt(i,j),True,4.3)
        for i in [1,3,7]:line([pt(*d['points'][i]),pt(*d['points'][i+4])],'traced')
    if key=='a329230':
        for j,v in enumerate(d['walks'][:2]):
            x=96+j*178
            pts=[(x+71*cos(i*tau/v['n']),118+71*sin(i*tau/v['n'])) for i in range(v['n'])]
            seq=[pts[i] for i in v['path']]
            line(seq,'light');line(seq,'traced',1.3)
            for i,q in enumerate(pts):dot(*q,i in v.get('blockedTargets',[]),2.7)
            text(x,217,'n = '+str(v['n']))
    if key=='a269304':
        for j,v in enumerate(d['paths']):
            pts=[(42+276*(a-v[0])/(v[-1]-v[0]),(40 if j==0 else 200)+(1 if j==0 else -1)*80*i/(len(v)-1)) for i,a in enumerate(v)]
            line(pts,'light');line(pts,'traced blue' if j else 'traced',1.7)
            for q in pts:dot(*q,j,2.1)
            text(24,pts[0][1],v[0])
        text(338,120,d['meet'],'blue')
    if key=='a262922':
        for i,r in enumerate(d['series']):
            v=r['values']
            pts=[(54+302*j/(len(v)-1),106+i*116-85*a/max(v)) for j,a in enumerate(v)]
            text(26,66+i*116,'R='+str(r['R']))
            line(pts,'light');line(pts,'traced blue' if i else 'traced',1.52)
            for q in pts:dot(*q,i,1.3)
    if key=='erdos-647':
        pts=[]
        for m,y in zip(d['m'],d['sums']):
            x=14*m
            line([(x,210),(x,210-y*5.5)],'blue' if m==24 else 'light',8)
            pts.append((x,210-y*5.5))
        line(pts,'traced',1.3)
        line([(9,210-5.5*27),(353,210-5.5*27)],'blue')
        text(332,226,24)
    if key=='erdos-661':
        get=lambda p:(82+68*p[0],19+68*p[1])
        for i,l in enumerate(d['groups']):
            for a,b in l['pairs']:line([get(d['A'][a]),get(d['B'][b])],f'family g{i}')
        for i,t in enumerate((d['A'],d['B'])):
            for q in t:dot(*get(q),i,5)
    if key=='hadamard-2676':
        for i,r in enumerate(d['matrix']):
            for j,a in enumerate(r):
                text(78+30*j,20+28*i,'+' if a==1 else '−','blue' if i in d['compare'] else '')
        for i in d['compare']:line([(64,30+28*i),(303,30+28*i)],'traced blue')
    if key=='a077408':
        for i,s in enumerate(d['steps'][:4]):
            text(185,48+i*52,s['a']+' + '+s['b']+' = '+s['sum'],'tiny')
            line([(62,63+i*52),(308,63+i*52)],f'traced blue g{i}')
    if key=='mo-415350':
        for i in range(20):
            x=50+54*(i%5);y=26+49*(i//5)
            for p,q in [((0,0),(23,-6)),((23,-6),(40,6)),((40,6),(17,12)),((17,12),(0,0)),((0,0),(0,24)),((17,12),(17,36)),((40,6),(40,30)),((0,24),(17,36)),((17,36),(40,30))]:
                line([(x+p[0],y+p[1]),(x+q[0],y+q[1])],'blue pulse' if i==19 else 'light',1.2)
        text(185,229,'20 × 7³')
    assert body,key
    graphic=''.join(body)
    return f'''<figure class="motif" data-visual="{key}"><div><svg role="img" aria-label="{escape(row['label']['en'])}" viewBox="0 0 370 240">{graphic}</svg></div>
<figcaption><div class="equation">{row["mathml"]}</div>
<p>{escape(row['label']['en'])}</p><div class="actions"><a class="inline" href="{escape(row['source'])}">Reference ↗</a>
<button class="animate" aria-pressed="false">Ⅱ</button></div></figcaption></figure>'''
