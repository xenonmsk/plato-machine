"""Render audited language mirrors from one parallel set of editorial texts."""
from pathlib import Path
from html import escape,unescape
import json,re

languages = ('en', 'ru', 'zh-hans')
missing = {lang: set() for lang in languages}
unchanged = re.compile(r'(?:S\d{4}(?:_\d+_\d+_-?1)?(?: · [\d.]+)?|T\*? = [\d.]+|d² = \d+|[A-Za-z]|[\d :.,-]+UTC)')
def unique(pairs):
    data = dict(pairs)
    if len(data) != len(pairs):
        raise ValueError('Duplicate editorial key')
    return data

def short_date(lang,d):
    month,day=map(int,d[5:].split('-'))
    if lang=='zh-hans':return f'{month}月{day}日'
    names=('янв. февр. мар. апр. мая июня июля авг. сент. окт. нояб. дек.' if lang=='ru'
           else 'Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec').split()
    return f'{day} {names[month-1]}'

def tr(lang, value, catalogue):
    if value in catalogue:
        return catalogue[value].get(lang,value)
    if not re.search(r'[a-zA-Z]',value):
        if lang=='ru' and re.fullmatch(r'\d{1,3}(,\d{3})+',value):
            return value.replace(',', '\u202f')
        return value
    if unchanged.fullmatch(value):
        return value
    m=re.fullmatch(r'Snapshot · (\d{4}-\d\d-\d\d) (\d\d:\d\d UTC)',value)
    if m:
        day,clock=m.groups()
        date=short_date(lang,day)
        year=day[:4]
        return {'en':f'Snapshot · {date} {year}, {clock}', 'ru':f'Данные на {date} {year}, {clock}',
                'zh-hans':f'数据快照 · {year}年{date} {clock}'}[lang]
    m=re.fullmatch(r'First logged (\d{4}-\d\d-\d\d) · Last activity (\d{4}-\d\d-\d\d)',value)
    if m:
        a,b=m.groups()
        return {'ru':f'Первая запись {a} · Последняя запись {b}',
                'zh-hans':f'首次记录 {a} · 最近记录 {b}','en':value}[lang]
    m=re.fullmatch(r'Daily passes · (\d+) days · (\d{4}-\d\d-\d\d) – (\d{4}-\d\d-\d\d)',value)
    if m:
        n,a,b=m.groups()
        title={'en':f'Daily passes · {n} days','ru':f'Проходы · {n} дней','zh-hans':f'每日研究次数 · {n} 天'}[lang]
        return f'{title} · {short_date(lang,a)} – {short_date(lang,b)}'
    m=re.fullmatch(r'(\d{4}-\d\d-\d\d UTC)( \(partial day\))? · (?:No data|Passes (\d+) · Reviews (\d+))',value)
    if m:
        day,partial,p,r=m.groups()
        if partial:
            day+={'en':partial,'ru':' (неполный день)','zh-hans':'（当日部分数据）'}[lang]
        counts=({'en':f'Passes {p} · Reviews {r}', 'ru':f'Проходы {p} · Проверки {r}',
                 'zh-hans':f'研究 {p} 次 · 评审 {r} 次'} if p is not None else
                {'en':'No data','ru':'Нет данных','zh-hans':'暂无数据'})
        return day+' · '+counts[lang]
    if re.fullmatch(r'Launch \(x, y\) = \([-0-9.]+, [-0-9.]+\)',value):
        return {'ru':'Начальная точка','zh-hans':'初始坐标','en':'Launch'}[lang]+value[6:]
    m=re.fullmatch(r'Fig\. (\d+)',value)
    if m:
        return {'ru':'Рис. ','zh-hans':'图 ','en':'Fig. '}[lang]+m[1]
    m=re.fullmatch(r'Trisolaris · from Sofia (\d+)',value)
    if m:
        return {'en':'Trisolaris · Sofia catalogue, row ','ru':'Trisolaris · Софийский каталог, строка ',
                'zh-hans':'Trisolaris · 索非亚目录第 '}[lang]+m[1]+(' 行' if lang=='zh-hans' else '')
    missing[lang].add(value)
    return value

def mirror(root):
    locale=root.parent/'locales'
    catalogue=json.loads((locale/'texts.json').read_text(),object_pairs_hook=unique)
    for source, entry in catalogue.items():
        if not {'ru','zh-hans'} <= set(entry) <= set(languages) or not all(
                isinstance(text,str) and text.strip() for text in (source,*entry.values())):
            raise ValueError('Incomplete translation: '+source[:100])
    originals=[p for p in sorted(root.rglob('index.html')) if p.relative_to(root).parts[0] not in languages]
    rev=json.loads((root/'data/version.json').read_text())['revision']
    for file in originals:
        source=file.read_text()
        rel=file.relative_to(root)
        slug=rel.parent.as_posix()+'/' if len(rel.parts)>1 else ''
        base='../'*(len(rel.parts)-1) or './'
        for lang in ('',*languages):
            k=lang or 'en'
            d=catalogue
            prefix=base+('../' if lang else '')
            def tx(v):
                inner=unescape(v).strip()
                if not inner:return v
                trans=tr(k,inner,d)
                return v if inner==trans else v[:len(v)-len(v.lstrip())]+escape(trans,quote=False)+v[len(v.rstrip()):]
            def attr(m):
                name,value=m.groups()
                if name in ('placeholder','aria-label','alt','title') or (name=='content' and 'width=' not in value):
                    value=escape(tr(k,unescape(value),d),quote=True)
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
