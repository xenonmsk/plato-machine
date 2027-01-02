"""Verify the published graph offline. Pass --json to emit it on stdout."""
import argparse
import json
import re
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import urljoin, urlsplit

ROOT = Path(__file__).resolve().parent / 'docs'
HOST = 'https://platomachine.ru/'
MIRROR = 'https://xenonmsk.github.io/plato-machine/'
LANG = {'x-default': '', 'en': 'en/', 'ru': 'ru/', 'zh-hans': 'zh-hans/'}
RAW = 'https://raw.githubusercontent.com/xenonmsk/plato-machine/'
REPO = 'https://github.com/xenonmsk/plato-machine/'


def check(ok, why):
    if not ok:
        raise ValueError(why)


class Page(HTMLParser):
    def __init__(self, path, text):
        super().__init__()
        self.base = HOST + path
        self.ids, self.links, self.cards = set(), set(), {}
        self.lang, self.canonical, self.alternates, self.stack = '', [], {}, []
        self.sections, self.topics = [], {}
        self.feed(text)
        self.close()

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        key = a.get('id')
        if key:
            check(key not in self.ids, (self.base, 'duplicate id', key))
            self.ids.add(key)
        if tag == 'html':
            self.lang = a.get('lang')
        if tag == 'link' and a.get('rel') == 'canonical':
            self.canonical.append(a['href'])
        if tag == 'link' and a.get('rel') == 'alternate' and 'hreflang' in a:
            check(a['hreflang'] not in self.alternates, (self.base, 'duplicate language'))
            self.alternates[a['hreflang']] = a['href']
        if tag == 'section':
            self.sections.append(key)
            if 'topic' in a.get('class','').split():
                self.topics[key] = []
        if tag == 'article':
            for section in self.sections:
                if section in self.topics and key:
                    self.topics[section].append(key)
            self.stack.append(self.cards.setdefault(key, set()) if key else set())
        if tag == 'a' and a.get('href'):
            link = urljoin(self.base, a['href'])
            self.links.add(link)
            if self.stack:
                self.stack[-1].add(link)

    def handle_endtag(self, tag):
        if tag == 'section' and self.sections:
            self.sections.pop()
        if tag == 'article' and self.stack:
            self.stack.pop()


def audit(root=ROOT):
    root = Path(root)
    def read(name):
        return json.loads((root/'data'/(name+'.json')).read_bytes())

    problems = read('public')['problems']
    ids = {r['id'] for r in problems}
    reading, editions, sources = read('reading'), read('editions'), read('sources')
    qs = read('questions')
    questions = {r['id']: r for r in qs}
    subjects = read('subjects')
    check(len(ids) == len(problems) and set(reading) == ids, 'problem identity')
    check(len(questions) == len(qs) and set(sources) == ids | set(questions), 'question identity')
    check(sorted(k for g in subjects for k in g['papers']) == sorted(editions), 'subject coverage')
    check(len({g['id'] for g in subjects}) == len(subjects), 'duplicate subject')
    cards = {k: 'p-'+r['articleId'] for k,r in editions.items()}
    check(len(set(cards.values())) == len(cards), 'duplicate paper identity')
    for slug, keys in reading.items():
        check(sorted(keys) == sorted(k for k,v in editions.items() if v['problem']==slug),
              ('incorrect reading list',slug))
    routes = {'':'research programme', 'papers/':'catalogue', 'three-body/':'seven questions',
              'atlas/':'orbit data', 'generator/':'orbit generator', 'tools/':'tools', 'about/':'methods'}
    routes.update({'problems/'+k+'/':'problem' for k in sorted(ids)})
    pages = {f.relative_to(root).as_posix()[:-10]:Page(f.relative_to(root).as_posix()[:-10], f.read_text())
             for f in sorted(root.rglob('index.html'))}
    check(set(pages)=={prefix+p for prefix in LANG.values() for p in routes}, 'orphan or missing page')
    reach, outgoing = {}, {}
    for path, page in pages.items():
        outgoing[path]=sorted(page.links)
        reach[path]=set()
        for url in page.links:
            if not url.startswith(HOST):
                continue
            dest=urlsplit(url)
            target=dest.path.lstrip('/')
            if target.endswith('/') or not target:
                check(target in pages and (not dest.fragment or dest.fragment in pages[target].ids),
                      ('dangling link',path,url))
                reach[path].add(target)

    def targets(group):
        if group in ids:
            return ['problems/'+group+'/']
        if group == 'trisolaris':
            return ['generator/']
        if group in questions or group in {'virial','syzygy-time','spatial-entropy'}:
            return ['three-body/#'+group]
        match=re.fullmatch(r'q(\d+)-q(\d+)',group)
        check(match,('orphan paper',group))
        qids=['q'+str(i) for i in range(int(match[1]),int(match[2])+1)]
        check(qids and set(qids)<=set(questions),('unknown question range',group))
        return ['three-body/#'+q for q in qids]

    def node(k):
        return 'papers/#'+cards[k]

    def current(k):
        return RAW+editions[k].get('revision',release)+'/research/'+k+'.pdf'

    archives=read('archives')
    insights={r['problem']:r for r in read('insights')}
    check(set(insights)==ids, 'current evidence coverage')
    check(len({r['id'] for r in sources.values()})==len(sources), 'duplicate claim identity')
    claims={}
    paper_nodes={}
    release_links=[u for u in pages['papers/'].links
                   if u.startswith(REPO+'blob/') and u.endswith('/research/EDITION-HISTORY.md')]
    check(len(release_links)==1, 'missing authoritative edition link')
    release=release_links[0].split('/blob/')[1].split('/')[0]
    check(re.fullmatch('[0-9a-f]{40}',release),'mutable edition')
    for prefix in LANG.values():
        base=HOST+prefix
        for path in routes:
            view=pages[prefix+path]
            check(view.lang==(prefix.strip('/') or 'en') and view.canonical==[base+path]
                  and view.alternates=={k:HOST+v+path for k,v in LANG.items()},('locale drift',prefix,path))
        for target in ('atlas/','generator/'):
            check(prefix+target in reach[prefix+'tools/'] and prefix+'tools/' in reach[prefix+target],
                  ('tool navigation',prefix,target))
        seen, stack=set(), [prefix]
        while stack:
            v=stack.pop()
            if v not in seen:
                seen.add(v)
                stack.extend(reach[v] & {prefix+p for p in routes})
        check({prefix+p for p in routes}<=seen,('unreachable pages',prefix))
        catalogue=pages[prefix+'papers/']
        check(set(cards.values())=={i for i in catalogue.cards if i.startswith('p-')},('catalogue identities',prefix))
        for group in subjects:
            order=group['lead']+[k for k in group['papers'] if k not in group['lead']]
            check(catalogue.topics.get(group['id'])==[cards[key] for key in order],
                  ('wrong topic or reading order',prefix,group['id']))
        for k,e in editions.items():
            links=catalogue.cards[cards[k]]
            owner=targets(e['problem'])
            back={u for u in links if u.startswith(HOST) and
                  re.search(r'/(problems/[^/]+/|three-body/#(?:q\d+|virial|syzygy-time|spatial-entropy)|generator/)$',u)}
            if e['problem']=='three-body-brake-infinity':
                owner.append('three-body/#q1')
            check(back and back<={base+t for t in owner},('paper backlink',prefix,k,sorted(back)))
            check({u for u in links if u.startswith(RAW) and u.endswith('.pdf')}=={current(k)},
                  ('current PDF',prefix,k))
            check(REPO+'blob/'+e['commit']+'/research/'+k+'.pdf' in links,('first edition',prefix,k))
            check({u for u in links if 'alphaxiv.org/abs/' in u}==({archives[k]} if k in archives else set()),
                  ('external edition',prefix,k))
            if k in archives:
                ext=e['alphaXiv']
                expected='public' if ext['sha256']==e['sha256'] else 'previous'
                check(ext['status']==expected and ext['url']==archives[k] and
                      (expected=='public' or ext['sha256']==e.get('previous',{}).get('sha256')),
                      ('archive revision',prefix,k))
            if e['relation']=='incorporated':
                check(e['synthesis']!=k and base+node(e['synthesis']) in links,('synthesis',k))
            actual=sorted(u[len(base):] for u in back)
            check(k not in paper_nodes or actual==paper_nodes[k]['returns'],('translation backlink',k))
            paper_nodes[k]=dict(id=node(k),owner=e['problem'],returns=actual,current=current(k),
                                sha256=e['sha256'],first=e['commit'],archive=e.get('alphaXiv'))
        for slug,r in sources.items():
            question=slug in questions
            path='three-body/' if question else 'problems/'+slug+'/'
            view=pages[prefix+path]
            if question:
                check(slug in view.cards, ('missing question',slug))
            links=view.cards[slug] if question else view.links
            proof=r.get('statement')
            if proof:
                lines='-L'.join(map(str,proof['lines']))
                url=REPO+'blob/'+proof['commit']+'/'+proof['file']+'#L'+lines
                check(url in links,('claim version',prefix,slug,url))
            else:
                url=None
            check(all(href in links for _,href in r['links']),('source location',prefix,slug))
            if not question:
                evidence=insights[slug]
                target=evidence['url'].replace('/main/research/', '/'+release+'/research/')
                check(evidence['id']==r['id'] and evidence['id'] in view.ids and target in links,
                      ('evidence target',prefix,slug))
                check(base+'#research' in links,('no research return',prefix,slug))
            claims[slug]=dict(id=r['id'],page=path+'#'+(slug if question else r['id']),
                              statement=url,credit=r['credit'],sources=r['links'])
        for slug,keys in reading.items():
            view=pages[prefix+'problems/'+slug+'/']
            for k in keys:
                check(current(k) in view.links or base+node(k) in view.links,('problem paper',prefix,slug,k))
        for q,row in questions.items():
            links=pages[prefix+'three-body/'].cards[q]
            dest='problems/three-body-brake-infinity/' if q=='q1' else 'three-body/#'+q
            leads=[k for k,e in editions.items() if e['relation']=='lead' and dest in targets(e['problem'])]
            check(row['source'] in links and any(current(k) in links or base+node(k) in links for k in leads),
                  ('question paper',prefix,q))
        for k,e in editions.items():
            if e['problem'] in {'virial','syzygy-time','spatial-entropy'}:
                view=pages[prefix+'three-body/']
                check(e['problem'] in view.ids and current(k) in view.links and base+node(k) in view.links,('scoped three-body paper',prefix,k))
            if e['problem']=='trisolaris':
                links=pages[prefix+'generator/'].links
                check(current(k) in links or base+node(k) in links,('generator paper',prefix,k))
    nodes={k:dict(purpose=v,parent='tools/' if k in ('generator/','atlas/') else
                  '#research' if k.startswith('problems/') else '' if k else None,
                  aliases=[prefix+k for prefix in LANG.values()]) for k,v in routes.items()}
    return dict(revision=read('version')['revision'],pages=nodes,claims=claims,locales=LANG,mirror=MIRROR,
                questions={q:'three-body/#'+q for q in questions},papers=paper_nodes,
                subjects=subjects,reading=reading,links=outgoing)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json',action='store_true')
    graph=audit()
    if parser.parse_args().json:
        print(json.dumps(graph,ensure_ascii=False,sort_keys=True,indent=2))
    else:
        print(f"Semantic graph: {len(graph['pages'])} pages, {len(graph['papers'])} papers")
