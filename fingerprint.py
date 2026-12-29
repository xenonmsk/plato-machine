"""Content-addressed browser resources. Pages and data feeds retain permanent URLs."""
from pathlib import Path
import hashlib, json, re

HASH=re.compile(r'-[0-9a-f]{12}\.[a-z0-9]+$')
def digest(b):
    return hashlib.sha256(b).hexdigest()

def assets(root,revision):
    names={}
    for p in root.rglob('*'):
        if p.is_symlink():raise ValueError(p)
    idx=root/'data'/'assets.json'
    prev=json.loads(idx.read_text()) if idx.exists() else {}
    if prev and prev['revision']>revision:
        raise ValueError('Refusing to package an older release')
    def put(p,b):
        target=p.with_name(p.stem+'-'+digest(b)[:12]+p.suffix)
        if target.is_symlink():raise ValueError(target)
        if not target.exists() or target.read_bytes()!=b: target.write_bytes(b)
        names[p.relative_to(root).as_posix()]=target.relative_to(root).as_posix()
    def sources(sub,extensions):
        return [p for p in sorted((root/sub).iterdir()) if p.suffix in extensions and not HASH.search(p.name)]
    for sub,ext in [('fonts',{'.woff2'}),('orbits',{'.svg','.json'}),('assets',{'.png','.svg'})]:
        for p in sources(sub,ext):put(p,p.read_bytes())
    for p in sources('assets',{'.css','.js'}):
        if p.name=='cinema.js':continue
        v=p.read_text()
        for a,b in names.items():
            if a.startswith('fonts/'):v=v.replace('../'+a,'../'+b)
        if p.name=='app.js':
            items={a:b for a,b in names.items() if a.startswith('orbits/')}
            v=v.replace('/* orbit-filenames */{}',json.dumps(items,sort_keys=True,separators=(',',':')))
        put(p,v.encode())
    previous=(prev.get('previous',[]) if prev.get('revision')==revision else list(prev.get('assets',{}).values()))
    carry=sorted(set(previous)-set(names.values()))
    live=set(names.values())|set(carry)
    for sub in ('assets','fonts','orbits'):
        for p in (root/sub).iterdir():
            if HASH.search(p.name) and p.relative_to(root).as_posix() not in live:
                if digest(p.read_bytes())[:12]!=p.stem[-12:]:raise ValueError(p)
                p.unlink()
    for name in live:
        if not re.fullmatch(r'(assets|orbits|fonts)/[a-zA-Z0-9_-]+-[0-9a-f]{12}\.[a-z0-9]+',name):
            raise ValueError(name)
        fp=root/name
        if not HASH.search(name) or fp.stem[-12:]!=digest(fp.read_bytes())[:12]:
            raise ValueError(name)
    idx.write_text(json.dumps(dict(revision=revision,assets=names,previous=carry),sort_keys=True,indent=2)+'\n')
    for p in root.rglob('index.html'):
        def rewrite(m):
            value=m[2]
            for src,dst in names.items():
                if value.endswith('/'+src):value=value[:-len(src)]+dst;break
            return m[1]+'="'+value+'"'
        text=re.sub(r'\b(href|src)="([^"]+)"',rewrite,p.read_text())
        if re.search(r'[\?&]v=\d+',text):raise ValueError('Versioned page '+str(p))
        p.write_text(text)
    return names
