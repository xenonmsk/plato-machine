"""Offline release check. Run after build.py and before staging a public release."""
import hashlib
import json
import re
import subprocess
import sys
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import parse_qs, urljoin, urlsplit, unquote

ROOT = Path(__file__).resolve().parent / 'docs'
HOST = 'https://platomachine.ru/'
STAMP = re.compile(r'-([a-f0-9]{12})\.[a-z0-9]+$')


def check(condition, context):
    if not condition:
        raise ValueError(context)


class Page(HTMLParser):
    def __init__(self, src):
        super().__init__()
        self.ids, self.links, self.orbits = set(), [], set()
        self.feed(src)
        self.close()

    def handle_starttag(self, tag, attrs):
        for key, value in attrs:
            if key == 'id':
                check(value not in self.ids, 'duplicate id ' + value)
                self.ids.add(value)
            if key in ('href', 'src', 'poster'):
                self.links.append(value)
            if key == 'data-orbits':
                self.orbits.update(value.split(','))


def main():
    manifest = ROOT / 'MANIFEST.json'
    files = json.loads(manifest.read_bytes())['files']
    check(manifest.stat().st_size <= 131072 and 0 < len(files) <= 512, 'manifest limits')
    index = json.loads((ROOT/'data/assets.json').read_bytes())
    check(index['revision'] == json.loads((ROOT/'data/version.json').read_bytes())['revision'],
          'asset index revision')
    hashed = set(index['assets'].values()) | set(index['previous'])
    check(hashed <= files.keys(), 'missing browser resource')
    check(not files.keys() & index['assets'].keys(), 'duplicate mutable asset')
    pages, links, total = {}, [], 0
    for name, sha in files.items():
        path = ROOT / name
        check(path.resolve() == path and path.is_relative_to(ROOT), name)
        data = path.read_bytes()
        check((name == ".nojekyll" or len(data) > 0) and len(data) <= 4194304 and hashlib.sha256(data).hexdigest() == sha, name)
        total += len(data)
        if path.suffix != ".txt" and name.startswith(("assets/", "fonts/", "orbits/")):
            m = STAMP.search(name)
            check(m and m[1] == sha[:12] and name in hashed, name)
        if name.endswith('.html'):
            page = pages[name] = Page(data.decode())
            links.extend((name, x) for x in page.links)
        if name.endswith('.css'):
            links.extend((name, x.strip(' "\'')) for x in re.findall(r'url\(([^)]+)\)', data.decode()))
        if path.suffix in {'.html', '.css', '.js', '.json', '.csv', '.txt', '.svg'}:
            check(not re.search(rb'(?i)(/Users/|/private/|/tmp/|xenonmsk/platon-machine|BEGIN [A-Z ]*PRIVATE KEY)', data), name)
    check(total <= 25165824, 'total size')
    for name, link in links:
        if link.startswith(('data:', 'mailto:')):
            continue
        url = urlsplit(urljoin(HOST + name.removesuffix('index.html'), link))
        if url.netloc != 'platomachine.ru':
            check(url.scheme == 'https', link)
            continue
        ref = unquote(url.path.lstrip('/'))
        if not ref or ref.endswith('/'):
            ref += 'index.html'
        query = parse_qs(url.query, keep_blank_values=True)
        check(ref in files and not {'v', 'rev', 'version'} & query.keys(), (name, link))
        if ref in pages and url.fragment:
            check(unquote(url.fragment) in pages[ref].ids, (name, link))
        if 'orbit' in query:
            check(query['orbit'][0] in pages[ref].orbits, (name, link))
    for name, page in pages.items():
        for key in page.orbits:
            for suffix in ('.svg', '.json'):
                check('orbits/' + key + suffix in index['assets'], (name, key))
    for slug in ('en/', 'ru/', 'zh-hans/'):
        check({p[len(slug):] for p in pages if p.startswith(slug)} ==
              {p for p in pages if not p.startswith(('en/', 'ru/', 'zh-hans/'))}, slug)
    sources = json.loads((ROOT/'data/sources.json').read_bytes())
    questions = json.loads((ROOT/'data/questions.json').read_bytes())
    records = json.loads((ROOT/'data/insights.json').read_bytes())
    check(set(sources) == {q['id'] for q in questions} | {r['problem'] for r in records},
          'missing scientific attribution')
    check(len(sources) == len({r['id'] for r in sources.values()}), 'repeated record ID')
    current = {record['problem']: record for record in records}
    for slug, item in current.items():
        citation = sources[slug]
        check((citation['id'], citation['date']) == (item['id'], item['date']),
              (slug, 'outdated research record'))
    editions = json.loads((ROOT/'data/editions.json').read_bytes())
    archives = json.loads((ROOT/'data/archives.json').read_bytes())
    check(set(archives) <= set(editions) and len(set(archives.values())) == len(archives),
          'orphan or duplicate archive link')
    research = ROOT.parent / 'research'
    subjects = json.loads((ROOT / 'data/subjects.json').read_bytes())
    reading = json.loads((ROOT / 'data/reading.json').read_bytes())
    public = json.loads((ROOT / 'data/public.json').read_bytes())
    ids = {problem['id'] for problem in public['problems']}
    check(sorted(key for group in subjects for key in group['papers']) == sorted(editions), 'subject index')
    check(set(reading) == ids, 'incomplete problem bibliography')
    for slug, keys in reading.items():
        check(set(keys) <= editions.keys() and len(keys) == len(set(keys)), (slug, 'invalid paper'))
    article_ids = [e['articleId'] for e in editions.values()]
    check(len(set(article_ids)) == len(editions), 'duplicate article ID')
    leads = set()
    for group in subjects:
        lead = group['lead']
        check(lead and set(lead) <= set(group['papers']) and len(set(lead)) == len(lead),
              (group['id'], 'missing or invalid lead article'))
        leads.update(lead)
    for key, edition in editions.items():
        check(re.fullmatch(r'[A-Za-z0-9-]+', edition['articleId']), (key, 'invalid article ID'))
        problem = edition['problem']
        check(key in reading[problem] if problem in reading else
              (problem=='virial' and key in {'period-spectrum/Periods','resolved-spectrum/Resolved','annulus-order/Order','itineraries/Itineraries','inertia-returns/Inertia','figure-eight-minimum/FigureEightMinimum','double-light/DoubleLight','one-light/OneLight'}) or
              (problem=='syzygy-time' and key=='longest-wait/LongestWait') or
              (problem=='spatial-entropy' and key=='spatial-entropy/Entropy') or
              (problem in {'q2-q5', 'q6', 'q7', 'trisolaris'} and key.startswith(problem+'/')),
              (key, 'problem mismatch'))
        check(edition['relation'] in ('lead', 'companion', 'incorporated')
              and (edition['relation'] == 'lead') == (key in leads), (key, 'reading order'))
        if edition['relation'] == 'incorporated':
            later = edition['synthesis']
            check(later in leads and editions[later]['problem'] == problem, (key, 'unrelated synthesis'))
        if 'previous' in edition:
            earlier = edition['previous']
            check(re.fullmatch('[0-9a-f]{40}', earlier['commit'])
                  and re.fullmatch('[0-9a-f]{64}', earlier['sha256'])
                  and earlier['sha256'] != edition['sha256'], (key, 'invalid previous edition'))
        for field in ('sha256', 'firstSha256'):
            check(re.fullmatch('[a-f0-9]{64}', edition[field]), (key, field))
        check(('alphaXiv' in edition) == (key in archives), (key, 'preprint mismatch'))
        if key in archives:
            record = edition['alphaXiv']
            same = record['sha256'] == edition['sha256']
            check(record['status'] == ('public' if same else 'previous')
                  and (same or record['sha256'] == edition['previous']['sha256']),
                  (key, 'external record does not match a known edition'))
            check(record['url'] == archives[key] and record['track'] == 'alphaXiv AI Track'
                  and re.fullmatch(r'https://www[.]alphaxiv[.]org/abs/[A-Za-z0-9._-]+', record['url']),
                  (key, 'wrong or superseded external version'))
        if research.is_dir():
            check(hashlib.sha256((research/(key+'.pdf')).read_bytes()).hexdigest()
                  == edition['sha256'], (key, 'changed PDF, review publication record'))
    if research.is_dir():
        actual = {f.relative_to(research).with_suffix('').as_posix() for f in research.rglob('*.pdf')}
        check(actual == set(editions), ('unlisted or missing papers', actual ^ set(editions)))
    for lang in ('', 'en/', 'ru/', 'zh-hans/'):
        catalogue = pages[lang+'papers/index.html'].links
        for problem in public['problems']:
            slug, status = problem['id'], problem['status']
            path = lang+'problems/'+slug+'/index.html'
            check(f'class="badge {status}"' in (ROOT/path).read_text(), (path, 'status drift'))
            for key in reading[slug]:
                check(any(u.endswith('/research/'+key+'.pdf') for u in pages[path].links),
                      (slug, key, 'missing related paper'))
        for key in editions:
            check('p-'+editions[key]['articleId'] in pages[lang+'papers/index.html'].ids,
                  (lang, key, 'missing article anchor'))
            suffix = '/research/'+key+'.pdf'
            check(any(u.startswith('https://raw.githubusercontent.com/xenonmsk/plato-machine/')
                      and u.endswith(suffix) for u in catalogue), (lang, key, 'missing PDF'))
        check(all(u in catalogue for u in archives.values()), (lang, 'missing preprint link'))
    for q in questions:
        credit = dict(sources[q['id']]['links'])
        check(q['source'] in credit.values() and credit.get(q['citation']) == q['prior'], q['id'])
    for slug, record in sources.items():
        credit = record['credit']
        check(credit['priority'] == 'not_claimed', (slug, 'priority requires a separate evidence review'))
        if 'statement' in record:
            check(credit['origin'] == 'project' and credit['review'] == 'preprint'
                  and credit['method'] in {'interval','analytic','conditional','exact'},
                  (slug, 'unsupported project attribution'))
            check(re.fullmatch('[0-9a-f]{40}', record['statement']['commit']), (slug, 'mutable claim'))
        else:
            check(credit['origin'] in {'external','illustration'} and credit['method'] == 'reference'
                  and credit['review'] == 'see_source', (slug, 'unattributed claim'))
        for prefix in ('', 'en/', 'ru/', 'zh-hans/'):
            name = prefix + ('three-body/' if slug.startswith('q') else 'problems/'+slug+'/') + 'index.html'
            if 'statement' in record:
                source=record['statement']
                x,y=source['lines']
                check(0<x<=y<=len((ROOT.parent/source['file']).read_text().splitlines()),slug)
                cite = f"/blob/{source['commit']}/{source['file']}#L{x}-L{y}"
                check(any(url.endswith(cite) for url in pages[name].links), (name,'proof version'))
            check('ref-'+slug in pages[name].ids, (prefix,slug))
            check(all(url in pages[name].links for label,url in record['links']), (name, 'sources'))
            check((ROOT/name).read_text().count('data-record="'+record['id']+'"') == 1, name)
    frontier=json.loads((ROOT/'data/frontier.json').read_bytes())
    check(len(frontier)==len({r['id'] for r in frontier})==len({r['section'] for r in frontier}), 'duplicate frontier identity')
    for r in frontier:
        k=r['paper']; e=editions[k]; st=r['statement']; full=ROOT.parent/st['file']; x,y=st['lines']
        check(r['id']==e['articleId'] and st['commit']==e['revision'] and re.fullmatch('[0-9a-f]{40}',st['commit']), (k,'frontier provenance'))
        check(st['file']=='research/'+k+'.tex' and full.is_file() and 0<x<=y<=len(full.read_text().splitlines()), (k,'frontier lines'))
        check(r['credit']=={'origin':'project','method':'exact','review':'preprint','priority':'not_claimed'}, (k,'frontier credit'))
        for prefix in ('','en/','ru/','zh-hans/'):
            name=prefix+'three-body/index.html'; view=pages[name]
            check(r['section'] in view.ids and (ROOT/name).read_text().count('data-frontier="'+r['id']+'"')==1, (k,prefix,'frontier section'))
            check(all(url in view.links for _,url in r['links']), (k,prefix,'frontier exact sources'))
            check(any(url.endswith('/blob/'+st['commit']+'/'+st['file']+'#L'+str(x)+'-L'+str(y)) for url in view.links), (k,prefix,'frontier claim'))
    subprocess.run([sys.executable, '-IB', ROOT.parent/'semantic.py'], check=True)
    subprocess.run([sys.executable, '-IB', ROOT/'data/validate_public.py',
                    ROOT/'data/public.json'], check=True)
    print(len(pages), 'pages,', len(links), 'references,', len(files), 'files,', total, 'bytes')


if __name__ == '__main__':
    main()
