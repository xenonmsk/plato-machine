"""Self-contained SVG teaching plates and finite checks for the public examples."""
from pathlib import Path
from html import escape
from math import sin,cos,tau,gcd,isqrt,floor
from itertools import combinations
import json

root=Path(__file__).resolve().parent
base=root/'docs'
registry=json.loads((base/'data/motifs.json').read_bytes())


def check(ok):
    if not ok:
        raise ValueError("Inconsistent example in the mathematical plates")


def factor(n):
    p=2
    while p*p<=n:
        if n%p==0:
            return max(p,factor(n//p))
        p+=1
    return n


def check_examples():
    d=registry['mse-3099983']['data']
    check(len(set(d['rows']))==len(set(d['cols']))==5)
    check(d['rows']==[x*x-d['offset'] for x in d['rowRoots']])
    check(d['cols']==[x*x for x in d['colRoots']])
    misses=[]
    for i,u in enumerate(d['rows']):
        for j,v in enumerate(d['cols']):
            s=u+v
            check(d['sums'][i][j]==s)
            r=isqrt(s)
            if s!=r*r:
                misses.append([i,j])
                check(d['between']==[r,r+1] and d['roots'][i][j] is None)
            else:
                check(d['roots'][i][j]==r)
    check(misses==[d['miss']]==[[2,3]])
    pts=registry['green-72']['data']['points']
    check(len(pts)==len(set(map(tuple,pts)))==16 and all(0<=k<8 for xy in pts for k in xy))
    for (a,b),(x,y),(i,j) in combinations(pts,3):
        check((x-a)*(j-b)!=(i-a)*(y-b))
    for walk in registry['a329230']['data']['walks']:
        n=walk['n']
        seq=[0]
        for step in range(1,n):
            a,b=(seq[-1]+step)%n,(seq[-1]-step)%n
            if a in seq and b in seq:
                check(walk['blockedAt']==step and walk['blockedTargets']==[a,b])
                break
            check(walk['signs'][step-1]==(1 if a not in seq else -1))
            seq.append(a if a not in seq else b)
        check(seq==walk['path'])
    d=registry['a269304']['data']
    for q in [*d['paths'],d['tail']]:
        check(all(y==x+x//factor(x)+1 for x,y in zip(q,q[1:])))
    check(set.intersection(*(set(x) for x in d['paths']))=={d['meet']})
    check([len(x)-1 for x in d['paths']]==d['steps'])
    for series in registry['a262922']['data']['series']:
        v=series['values']
        check(v[0]==1)
        for m,(x,y) in enumerate(zip(v,v[1:]),2):
            g=gcd(m,x)
            check(g==series['gcd'][m-1] and y==(x+m+series['R'] if g==1 else x//g))
    d=registry['erdos-647']['data']
    for m,t,s in zip(d['m'],d['tau'],d['sums']):
        check(t==sum(m%j==0 for j in range(1,m+1)) and s==m+t)
    check(d['excluded']==[n for n in range(25,31) if 24+8>n+2])
    d=registry['erdos-661']['data']
    check(len(set(map(tuple,d['A']+d['B'])))==16)
    for g in d['groups']:
        check(g['pairs']==[[i,j] for i,(x,y) in enumerate(d['A']) for j,(a,b) in enumerate(d['B'])
                          if (x-a)**2+(y-b)**2==g['d2']])
    check(sum(len(g['pairs']) for g in d['groups'])==64)
    d=registry['erdos-151']['data']
    edges=set(map(tuple,d['edges']))
    cliques=[set(c) for k in range(2,8) for c in combinations(range(7),k) if set(combinations(c,2))<=edges]
    maxima=[c for c in cliques if not any(c<t for t in cliques)]
    check(all(c in maxima for c in map(set,d['cliques'])) and len(maxima)==4)
    check(all(c.intersection(d['hit']) for c in maxima))
    check(all({d['omit'],i} in maxima for i in d['forced']))
    d=registry['erdos-813']['data']
    check(all(any(set(t)<=set(s) for t in d['triangles']) for s in combinations(range(9),7)))
    check(set(map(tuple,d['edges']))=={e for t in d['triangles'] for e in combinations(t,2)})
    d=registry['hadamard-2676']['data']
    M=d['matrix']
    check(len(M)==8 and all(len(r)==8 and set(r)<={1,-1} for r in M))
    check(all(sum(x*y for x,y in zip(a,b))==0 for a,b in combinations(M,2)))
    d=registry['mo-415350']['data']
    check(d['x']==19 and d['y']==7 and 19**3+1==20*7**3==d['dividend'])
    check(d['quotient']==20 and d['k']==-1 and d['valid'] is False)
    n=103
    for step in registry['a077408']['data']['steps']:
        check(int(step['a'],3)==n and step['b']==step['a'][::-1])
        n+=int(step['b'],3)
        check(int(step['sum'],3)==step['decimal']==n)
    # Match all display vertices, including adaptive samples at close approaches.
    outline=json.loads((base/'data/contour.json').read_bytes())
    source=json.loads((base/'orbits/s1367.json').read_bytes())
    check(outline['record'].upper()==source['name']=='S1367')
    samples=[[i,*p] for i,p in enumerate(source['points'])]+source['detail']
    samples=sorted(p for p in samples if p[0]<=(len(source['points'])-1)/2)
    X=[x for p in samples for x in p[1::2]]
    Y=[y for p in samples for y in p[2::2]]
    k=min(142/(max(X)-min(X)),94/(max(Y)-min(Y)))
    x,y=(max(X)+min(X))/2,(max(Y)+min(Y))/2
    for j in range(3):
        q=[]
        for p in samples:
            pair=[floor((p[2*j+1]-x)*k*10+.5)/10,floor((y-p[2*j+2])*k*10+.5)/10]
            if not q or q[-1]!=pair:q.append(pair)
        check(q==outline['paths'][j])



check_examples()


def plate(key):
    row=registry[key]
    d=row['data']
    body=[]
    def line(points,kind='',width=1):
        xy=' '.join(f'{x:.2f},{y:.2f}' for x,y in points)
        body.append(f'<polyline points="{xy}" class="{kind}" stroke-width="{width}" pathLength="1"/>')
    def dot(x,y,on=False,r=3.4):
        body.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" class="{"blue" if on else ""}"/>')
    def box(x,y,w,h,kind='area'):
        body.append(f'<rect fill="none" class="{kind}" x="{x}" y="{y}" width="{w}" height="{h}"/>')
    def text(x,y,s,kind=''):
        body.append(f'<text x="{x:.2f}" y="{y:.2f}" class="{kind}">{escape(str(s))}</text>')
    def trace(points,kind='',width=1):
        line(points,'light',width*.7)
        line(points,'draw '+kind,width)
    if key=='three-body-brake-infinity':
        paths=json.loads((base/'data/contour.json').read_text())['paths']
        for i,q in enumerate(paths):
            points=[(185+2.14*x,119+2.14*y) for x,y in q]
            line(points,'hair hint',.45)
            line(points,'hair draw '+('blue' if i==0 else ''),.62)
    if key=='erdos-151':
        pts=[(37+296*x,15+207*y) for x,y in d['points']]
        for i,j in d['edges']:
            line([pts[i],pts[j]],'light',1.15)
            if j in d['forced']:
                line([pts[i],pts[j]],'blue draw',1.8)
        for i,q in enumerate(pts):
            dot(*q,i in d['hit'],5)
        for i in d['forced']:
            x,y=pts[i]
            body.append(f'<circle class="ring retain" cx="{x}" cy="{y}" r="10"/>')
        text(200,119,'v','tiny')
    if key=='erdos-813':
        pts=[(36+298*x,11+218*y) for x,y in d['points']]
        for i,(a,b,c) in enumerate(d['triangles']):
            q=[pts[k] for k in [a,b,c,a]]
            line(q,'light',1)
            line(q,f'cycle blue c{i}',1.9)
        for i,q in enumerate(pts):
            dot(*q,r=4.3)
            # Mark a seven-vertex subset: one whole triangle and two vertices
            # from each remaining triangle. Ring membership follows the phase.
            if i%3==2:
                style='cycle c'+str(i//3)
            else:style=''
            body.append(f'<circle class="ring {style}" cx="{q[0]}" cy="{q[1]}" r="8.8"/>')
    if key=='mse-3099983':
        a,b=d['miss']
        box(22,15+42*a,325,42,'area first')
        box(22+65*b,15,65,210,'area second')
        box(22+65*b,15+42*a,65,42,'square')
        for i in range(6):
            line([(22,15+42*i),(347,15+42*i)],'light',.74)
            line([(22+i*65,15),(22+i*65,225)],'light',.74)
        box(22+65*b,15+42*a,65,42,'frame retain')
        for i,r in enumerate(d['roots']):
            for j,val in enumerate(r):
                text(54.5+65*j,36+42*i,'×' if val is None else val,'cross blue' if val is None else 'tiny')
    if key=='green-72':
        def pt(x,y):
            return 80+30*x,225-30*y
        for i in range(8):
            for j in range(8):
                dot(*pt(i,j),False,1)
        for i,(a,b) in enumerate(d['lines'][:3]):
            line([pt(*d['points'][a]),pt(*d['points'][b])],f'cycle c{i}',1)
        for i,j in d['points']:dot(*pt(i,j),True,4.2)
    if key=='a329230':
        for j,v in enumerate(d['walks']):
            x=97+j*176
            pts=[(x+71*cos(i*tau/v['n']),116+71*sin(i*tau/v['n'])) for i in range(v['n'])]
            trace([pts[i] for i in v['path']],'',1.2)
            if v['blockedTargets']:
                for i in v['blockedTargets']:
                    line([pts[v['path'][-1]],pts[i]],'dash blue retain',1.2)
            for i,q in enumerate(pts):dot(*q,i in v['blockedTargets'],2.85)
            text(x,214,'n = '+str(v['n']))
    if key=='a269304':
        def xval(x):return 41+264*(x-97)/(421-97)
        for j,v in enumerate(d['paths']):
            start=25 if j==0 else 215
            pts=[(xval(x),start+(120-start)*i/(len(v)-1)) for i,x in enumerate(v)]
            trace(pts,'blue' if j else '',1.32)
            for q in pts:dot(*q,j,1.9)
            text(pts[0][0]-23,start,v[0],'tiny')
        dot(305,120,True,4)
        text(332,120,d['meet'],'blue')
    if key=='a262922':
        peak=max(max(t['values']) for t in d['series'])
        for i,r in enumerate(d['series']):
            v=r['values']
            y0=106+i*116
            pts=[(56+296*j/(len(v)-1),y0-92*a/peak) for j,a in enumerate(v)]
            text(26,67+i*116,'R='+str(r['R']),'tiny')
            line([(53,y0),(355,y0)],'light',.5)
            trace(pts,'blue' if i else '',1.2)
            for x,y in pts:dot(x,y,i,1.45)
    if key=='erdos-647':
        for i in range(4):box(17+78*i,21,78,188,f"area scan s{i}")
        for m,y in zip(d['m'],d['sums']):
            x=11+13*m
            line([(x,207),(x,207-y*5.6)],'blue' if m==24 else 'light',6)
        trace([(11,207-5.6*27),(353,207-5.6*27)],'',1)
        text(346,42,27,'tiny')
        text(323,15,32,'blue tiny')
        for m in [1,8,16,24]:
            text(11+13*m,226,m,'tiny')
    if key=='erdos-661':
        def pt661(p):return 82+68*p[0],19+68*p[1]
        for i,group in enumerate(d['groups']):
            text(333,49+47*i,"d² = "+str(group['d2']),f'distance c{i} tiny')
            for a,b in group['pairs']:
                line([pt661(d['A'][a]),pt661(d['B'][b])],f'distance c{i}',.9)
        for i,t in enumerate((d['A'],d['B'])):
            for q in t:dot(*pt661(q),i,4.8)
    if key=='hadamard-2676':
        for j in range(4):box(65+60*j,7,60,222,f"area scan s{j}")
        for i in d['compare']:box(65,7+28*i,240,26,'area first')
        for i,r in enumerate(d['matrix']):
            for j,a in enumerate(r):
                text(80+30*j,20+28*i,'+' if a==1 else '−','blue' if i in d['compare'] else '')
        for i in d['compare']:line([(65,33+28*i),(305,33+28*i)],'draw blue',.8)
    if key=='a077408':
        for i,s in enumerate(d['steps'][:4]):
            text(185,48+i*50,s['a']+' + '+s['b']+' = '+s['sum'],'ternary')
            line([(72,63+i*50),(298,63+i*50)],f'distance blue c{i}',1.1)
    if key=='mo-415350':
        for i in range(20):
            x=55+54*(i%5);y=22+47*(i//5)
            box(x-4,y-9,48,48,f"area scan s{i//5}")
            for seq in [[(0,0),(23,-6),(40,6),(17,12),(0,0),(0,24),(17,36),(40,30),(40,6)],[(17,12),(17,36)]]:
                points=[(x+a,y+b) for a,b in seq]
                line(points,'blue' if i==19 else 'light',1 if i==19 else .8)
                if i==19:line(points,'draw blue',2)
        text(185,225,'20 × 7³')
    if not body:raise ValueError(f'Unknown plate {key}')
    graphic=''.join(body)
    extra='<a class="inline" href="~/atlas/?orbit=s1367">S1367 ↗</a>' if key=='three-body-brake-infinity' else ''
    return f'''<figure class="motif" data-visual="{key}"><div><svg role="img" aria-label="{escape(row['label']['en'])}" viewBox="0 0 370 240">{graphic}</svg></div>
<figcaption><div class="equation">{row["mathml"]}</div>
<p>{escape(row['label']['en'])}</p><div class="actions"><a class="inline" href="{escape(row['source'])}">Reference ↗</a>{extra}
<button class="animate" aria-pressed="false">Ⅱ</button></div></figcaption></figure>'''
