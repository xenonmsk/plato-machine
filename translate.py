"""Publish locale mirrors while keeping all data, files and page identifiers shared."""
from pathlib import Path
from html import escape,unescape
import json, re
from urllib.parse import urlsplit
languages=('en','ru','zh-hans')
missing={k:set() for k in languages}
def tr(k,v,d):
    if k=='en':return d.get(v,v)
    if not re.search(r'[A-Za-z]',v):return v
    if v in d:return d[v]
    captures=re.fullmatch(r'Trace ([0-9,]+) research passes across ([0-9,]+) questions\. Learn how we test a claim and what a review can establish\.',v)
    if captures:
        a,b=captures.groups()
        return f'Задач в журнале — {b}, исследовательских проходов — {a.replace(",", " ")}. Как мы проверяем результат и что показывает рецензия.' if k=="ru" else f'在 {b} 个问题上开展了 {a} 轮研究。了解我们如何检验命题，以及评审能确认什么。'
    if re.match(r"^.+ · 20[0-9]{2}-",v) and v.split(' · ')[0] in d: return d[v.split(' · ')[0]]+' · '+v.split(' · ')[-1]
    if v.startswith('Fig. '):return ('Рис. ' if k=='ru' else '图 ')+v[5:]
    if v.startswith('Trisolaris · from Sofia '):return ('Trisolaris · София ' if k=='ru' else 'Trisolaris · 索非亚 ')+v.split()[-1]
    if v.startswith("Q") and " · " in v and k!="en":
        a,b=v.split(" · ",1)
        if b in ("Part I","Part II","Further results","Supplement","Related"):
            w={"Part I":("Часть I","第一部分"),"Part II":("Часть II","第二部分"),"Further results":("Дополнение","进一步的结果"),"Supplement":("Приложение","补充材料"),"Related":("Связанная задача","相关问题")}
            return a+" · "+w[b][k=="zh-hans"]
    if v.endswith(' · Plato machine'):return tr(k,v.removesuffix(' · Plato machine'),d)+' · Plato machine'
    for x in ('Plato machine','Trisolaris','GitHub','MIT','PDF','JSON','OEIS ','S0','S1','S4','S8','S2','T = ','T* ','© Plato','N = ','Q1','Q2','Q3','Q4','Q5','Q6','Q7','python ','bash ','T^'):
        if v.startswith(x) and x not in ('Plato machine',):return v
    if v in ['Plato machine','T','T*','N','n','G','T =','OEIS','π']:return v
    if v.startswith('Launch (x, y) ='):return d.get('Launch (x, y)','Launch (x, y)')+v[len('Launch (x, y)'):]
    if 'research passes' in v and v[0].isdigit():return d.get('Research passes','Research passes')+' · '+v.split()[0]
    daily=re.fullmatch(r'Research passes by day · (\d+) days ending ([\d-]+)',v)
    if daily:
        days,end=daily.groups()
        return f'Исследовательские проходы по дням · {days} дней по {end} включительно' if k=='ru' else f'每日研究轮次 · 截至 {end} 的 {days} 天'
    interval=re.fullmatch(r'Passes over the last (\d+) days, ending ([\d-]+)',v)
    if interval:
        days,end=interval.groups()
        return f'Исследовательские проходы за {days} дн. по {end} включительно' if k=='ru' else f'截至 {end} 的近 {days} 天研究轮次'
    if v.startswith('First logged '):return v.replace('First logged', d.get('First logged','First logged')).replace('Last activity',d.get('Last activity','Last activity'))
    if v.startswith('Snapshot · '):return d.get('Snapshot','Snapshot')+v[8:]
    if re.match(r'^S\d{4}',v) or re.fullmatch(r'[\d .·,:+-]+UTC',v):return v
    missing[k].add(v)
    return v

def mirror(root):
    locale=root.parent/'locales'
    books={lang:{} for lang in languages}
    for lang in languages[1:]:
        for field in ('portfolio','science','ui','extra','patch','latest'):
            p=locale/(field+'-'+lang+'.json')
            if p.is_file():books[lang].update(json.loads(p.read_text()))
    for lang in languages:
        books[lang].update(json.loads((locale/('editorial-'+lang+'.json')).read_text()))
    reader=json.loads((locale/'reader-ru.json').read_text())
    def edited(lang,value):
        if lang!='ru':return value
        if value.startswith("Исследовательские проходы · "):
            return value.replace('Исследовательские проходы','Завершённые исследования',1)
        return reader.get(value,value)
    originals=[p for p in sorted(root.rglob('index.html')) if p.relative_to(root).parts[0] not in languages]
    rev=json.loads((root/'data/version.json').read_text())['revision']
    for file in originals:
        source=file.read_text()
        rel=file.relative_to(root)
        slug=rel.parent.as_posix()+'/' if len(rel.parts)>1 else ''
        base='../'*(len(rel.parts)-1) or './'
        for lang in ('',*languages):
            k=lang or 'en'
            d=books[k]
            prefix=base+('../' if lang else '')
            def tx(v):
                inner=unescape(v).strip()
                if not inner:return v
                trans=edited(k,tr(k,inner,d))
                return v if inner==trans else v[:len(v)-len(v.lstrip())]+escape(trans,quote=False)+v[len(v.rstrip()):]
            def attr(m):
                name,value=m.groups()
                if name in ('placeholder','aria-label','alt','title') or (name=='content' and 'width=' not in value):
                    value=escape(edited(k,tr(k,unescape(value),d)),quote=True)
                elif lang:
                    if name in ('data-base','src'):value='../'+value
                    elif name=='href' and value.startswith(base) and value[len(base):].startswith(('assets/','orbits/','data/','fonts/')):value='../'+value
                return name+'="'+value+'"'
            parts=re.split(r'(<[^>]+>)',source)
            mathmode=False
            for n,v in enumerate(parts):
                if v.startswith("<math "):mathmode=True
                if v=="</math>":mathmode=False
                if mathmode or re.fullmatch(r"[A-Za-z]|R=\d|n = \d+",v.strip()):continue
                parts[n]=re.sub(r'\b(placeholder|aria-label|alt|title|src|href|data-base|content)="([^"]*)"',attr,v) if n%2 else tx(v)
            out=''.join(parts).replace('lang="en"',f'lang="{k}"').replace('<body ',f'<body data-local="{base}" ')
            urls={ln:'https://platomachine.ru/'+ln+'/'+slug for ln in languages}
            urls['x-default']='https://platomachine.ru/'+slug
            out=re.sub(r'<link rel="canonical"[^>]*>',f'<link rel="canonical" href="{urls[lang or "x-default"]}">' + ''.join(f'<link rel="alternate" hreflang="{ln}" href="{u}">' for ln,u in urls.items()),out)
            options=''.join(f'<a lang="{ln}" hreflang="{ln}" href="{prefix}{ln}/{slug}"'+(' aria-current="true"' if ln==k else '')+'>'+name+'</a>' for ln,name in zip(languages,['English','Русский','简体中文']))
            switch=f'<details class="locale"><summary aria-label="Language">{ {"en":"EN","ru":"RU","zh-hans":"中文"}[k]} <span>⌄</span></summary><div>{options}</div></details>'
            out=out.replace('<a class="git"', '<div class="rightnav">'+switch+'<a class="git"').replace('</button></div></header>', '</button></div></div></header>',1)
            out=out.replace('aria-label="Language"', 'aria-label="'+{'ru':'Язык','en':'Language','zh-hans':'语言'}[k]+'"')
            if slug=='three-body/':
                out=out.replace('r^(257/2)','<i>r</i><sup>257/2</sup>')
            dest=root/lang/rel
            dest.parent.mkdir(exist_ok=True,parents=True)
            dest.write_text(out)
    print('Localized',len(originals),'pages. Untranslated strings', {k:len(v) for k,v in missing.items()})
    if any(missing.values()):
        raise ValueError('Missing translations '+repr({k: sorted(v)[:4] for k, v in missing.items() if v}))
