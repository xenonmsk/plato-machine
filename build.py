"""Generate the public site from curated data using the standard library."""
from pathlib import Path
import json,html,csv,datetime,math,re,os
root=Path(__file__).resolve().parent/'docs'
rev=json.loads((root/'data/version.json').read_text())['revision']
info=json.loads((root/'data/public.json').read_text())
problems=info['problems']
totals=info['totals']
asof=info['asOf'].replace('T',' ')[:16]+' UTC'
repo='https://github.com/xenonmsk/plato-machine'
release="76c6d62a2f1efe95f89e7888377209b4506dc6a5"
research=repo+f"/tree/{release}/research/"
survey='https://arxiv.org/html/2612.31057v1#S4'
dub='https://github.com/Dubrzr/three-body-proofs/blob/f164c54a080da9324e95b47043c8e85a886d0136/results/'
fmt=lambda n:f'{n:,}'
esc=html.escape
labels={'active':'Active','on_hold':'On hold','audit':'Under review','closed_external':'External result','closed_internal':'Completed','archived':'Archived','pilot':'Pilot'}
def icon(n):
    paths={'ne':'M5 19 19 5M6 5h13v13','arrow':'M3 12h17m-7-7 7 7-7 7','down':'M12 3v18m-7-7 7 7 7-7','back':'M21 12H4m7-7-7 7 7 7','prev':'M15 5l-7 7 7 7','next':'M9 5l7 7-7 7','pause':'M8 5v14M16 5v14','play':'M6 4l13 8-13 8Z','menu':'M2 8h20M2 16h20','find':'M15 15l6 6M17 10a7 7 0 1 1-14 0 7 7 0 1 1 14 0','plus':'M12 4v16M4 12h16'}
    return f'<svg class="ic {n}" viewBox="0 0 24 24" aria-hidden="true"><path d="{paths[n]}"/></svg>'
def link(href,label,cls='inline',ic='ne'):
    return f'<a class="{cls}" href="{esc(href)}">{esc(label)} {icon(ic) if ic else ""}</a>'
def badge(p):return f'<span class="badge {p["status"]}">{labels[p["status"]]}</span>'
logo='<a class="logo" href="~/"><img width="42" height="42" alt="" src="~/assets/mark.svg">Plato machine</a>'
navs={'#research':'Research','three-body/':'Three-body problem','tools/':'Tools','papers/':'Papers & data','about/':'About'}
def page(path,title,body,descr='Open research in mathematics. Explore the three-body problem, follow work on open questions and reproduce our calculations.'):
    out=root/path/'index.html'
    out.parent.mkdir(exist_ok=True,parents=True)
    base='../'*len(Path(path).parts) or './'
    nav=''.join(f'<a href="~/{k}"'+(' aria-current="page"' if k==path else '')+'>'+v+'</a>' for k,v in navs.items())
    text=f"""<!doctype html>
<html lang="en"><head>
<meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>{esc(title)} · Plato machine</title>
<meta name="description" content="{esc(descr)}"><link rel="canonical" href="https://platomachine.ru/{path}">
<link rel="icon" type="image/png" sizes="32x32" href="~/assets/tab.png"><link rel="icon" type="image/svg+xml" sizes="any" href="~/assets/favicon.svg"><link rel="apple-touch-icon" sizes="180x180" href="~/assets/touch.png"><link rel="preload" as="font" type="font/woff2" href="~/fonts/newsreader-latin-wght-normal.woff2" crossorigin>
<link rel="stylesheet" href="~/assets/style.css"><link rel="stylesheet" href="~/assets/pages.css"><script defer src="~/assets/cinema.js"></script><script defer src="~/assets/app.js"></script></head>
<body data-base="~/" data-release="{rev}"><header class="header"><div class="wrap mast">{logo}<nav id="nav">{nav}</nav><a class="git" href="{repo}">GitHub {icon('ne')}</a><button class="menu" aria-controls="nav" aria-label="Toggle navigation" aria-expanded="false">{icon('menu')}</button></div></header>
<main class="wrap">{body}</main>
<footer class="footer wrap">{logo}<div class="group">{link('~/about/','About','inline','')}{link('~/data/public.json','Research data')}{link(repo,'GitHub')}</div><div class="founder"><span>Konstantin Maltsev, Founder of Plato Machine</span><a class="inline" href="mailto:maltsevkonstantin@gmail.com">maltsevkonstantin@gmail.com</a></div></footer></body></html>"""
    script='<script defer src="~/assets/cinema.js"></script>'
    if 'id="relief"' in text:text=text.replace(script,script.replace('cinema.js','landscape.js'))
    else:text=text.replace(script,'')
    if path.startswith('problems/'):
        text=text.replace('</head>','<link rel="stylesheet" href="~/assets/figures.css"></head>')
    if path=="generator/":
        text=text.replace('</head>', '<link rel="stylesheet" href="~/assets/strip.css"><script defer src="~/assets/strip.js"></script></head>')
    text=text.replace(repo+'/tree/main/research/',research).replace(repo+'/blob/main/research/',repo+'/blob/'+release+'/research/')
    out.write_text(text.replace('~/',base))
tracks=['s0002_15_8_-1','s0919_9_1_1','s0068_7_3_1','s1367_5_2_1','s1367','s0919','s0028_10_7_1','s0068','s0002']
traj={k:json.loads((root/'orbits'/(k+'.json')).read_bytes()) for k in tracks}
legend=json.loads((root.parent/'locales/guide.json').read_text())
archives=json.loads((root/'data/archives.json').read_text())
def archive(key):
    if key not in archives:
        return ''
    prior = editions[key]['alphaXiv']['status'] == 'previous'
    return link(archives[key], 'alphaXiv · prior edition' if prior else 'alphaXiv AI')
def note(key,url):
    extra = '<span class="diagram-key">The highlights show how to read the diagram. They do not represent physical motion.</span>' if key in ('mo-415350','erdos-647','hadamard-2676','green-72','erdos-661','erdos-813','erdos-151','mse-3099983') else ''
    return f'<details class="explain"><summary>{legend["guide"]}</summary><div><p>{esc(legend[key])}</p>{extra}<a href="{esc(url)}">{legend["origin"]}</a></div></details>'
def starts():
    def triangle(e,offset):
        xi=(1+math.sqrt(1+4*e*e))/2
        x=offset+26*e*xi
        y=45-26*e*math.sqrt((1-e*e)*(1+1/xi))
        return f'<path d="M{offset-26} 45H{offset+26}L{x:.3f} {y:.3f}Z"/>'+''.join(f'<circle cx="{u}" cy="{v}" r="2.7"/><text x="{u}" y="{v+13 if j<3 else v-6}">{j}</text>' for j,(u,v) in enumerate([(offset-26,45),(offset+26,45),(x,y)],1))
    return f'<svg class="starts" role="img" aria-label="{legend["samples"]}" viewBox="0 0 170 62">{triangle(.39,38)}{triangle(.8,120)}</svg>'
def player(first='s1367'):
    return f'''<figure class="scene" data-orbits="{','.join(tracks)}" data-default="{first}">
<div class="chart"><img src="~/orbits/{first}.svg" alt="Three equal masses moving in the plane"><canvas aria-label="Numerical trajectory for three bodies in one physical plane"></canvas></div>
<figcaption class="ctrl"><a class="micro" id="inspect" href="~/atlas/?orbit={first}"><b id="fig">Fig. {tracks.index(first)+1:02d}</b><strong id="tag">{traj[first]["name"]}</strong>{icon("ne")}</a>
<button id="toggle" aria-label="Pause orbit">{icon('pause')}{icon('play')}</button>
<input aria-label="Position in one orbital period" class="scrub" type="range" min="0" max="100000" value="13500">
<span class="group"><button id="prev" aria-label="Previous orbit">{icon('prev')}</button><button id="next" aria-label="Next orbit">{icon('next')}</button></span></figcaption>
<div class="readout"><span id="attribution">{"Trisolaris · from Sofia "+str(int(first[1:5])) if "_" in first else "Sofia seed · Hristov et al."}</span><span id="period-label">T = {traj[first]["period"]:.5f}</span></div>{note("view",repo+"/blob/79299569812d684045dbde3e59900a0ce5678e80/docs/orbits/CREDITS.md")}</figure>'''
def section(title,rest='',sub=''):
    return f'<div class="row sectionhead"><h2>{title}{f"<sup>{sub}</sup>" if sub else ""}</h2>{rest}</div>'
def meters(p,metrics):
    return '<div class="numbers">'+''.join(f'<div class="stat"><strong>{fmt(p[k])}</strong><div>{l}</div></div>' for k,l in metrics)+'</div>'
def window(n):
    end=datetime.date.fromisoformat(info['asOf'][:10])
    return [(end-datetime.timedelta(days=i)).isoformat() for i in reversed(range(n))]
def caption(n):
    days=window(n)
    return f'Daily passes · {n} days · {days[0]} – {days[-1]}'
def activity(n):
    scale='Each row has its own scale.' if n==18 else 'Heights are relative to the peak in this period.'
    return f'''<div class="daily-key small"><div><time datetime="{info['asOf']}">Snapshot · {asof}</time><b>{caption(n)}</b></div>
    <span>Bars count completed passes per UTC day, including unsuccessful ones.</span> <span>{scale}</span>
    <span>Dots mean no data, dashes mean zero. The last day is partial.</span> <span>Totals cover the full log.</span></div>'''
def spark(p,long=False):
    daily={v['date']:v for v in p['daily']}
    dates=window(28 if long else 18)
    peak=max(daily.get(d,{}).get('attempts',0) for d in dates) or 1
    bars=[]
    for d in dates:
        row=daily.get(d,{})
        y=row.get('attempts',0)
        known=p['first'] and d>=p['first']
        label=f"Passes {y} · Reviews {row.get('reviews',0)}" if known else 'No data'
        day=d+' UTC'+(' (partial day)' if d==dates[-1] else '')
        state='positive' if y else 'zero' if known else 'unknown'
        bars.append(f'<i class="{state}" style="--height:{100*y/peak:.2f}%" title="{day} · {label}"></i>')
    return f'<span class="spark" role="img" aria-label="{caption(len(dates))}"><span class="bars">{"".join(bars)}</span></span>'
def row(p):
    return f'''<div class="grid entry" data-status="{p["status"]}">
<a href="~/problems/{p["id"]}/"><span class="micro">{esc(p["short"])}</span><strong>{esc(p["title"])}</strong></a>
<span class="small">{esc(p["field"])}</span>{badge(p)}<span class="nums">{fmt(p["attempts"])}</span>
<span class="nums">{fmt(p["lemmas"])}</span>{spark(p)}{icon("arrow")}</div>'''
filters='<div class="tabs" aria-label="Filter research">' + ''.join(f'<button data-filter="{k}" aria-pressed="{str(k=="all").lower()}">{v}</button>' for k,v in [('all','All'),('active','Active'),('on_hold','On hold'),('audit','Under review'),('past','Past')] if k!='audit' or any(p['status']=='audit' for p in problems)) +'<button id="search" aria-label="Search research" aria-expanded="false">'+icon("find")+'</button></div>'
index=f'''<section class="block" id="research">{section("Research index",filters,len(problems))}
{activity(18)}
<div class="filter" hidden><input id="find" type="search" placeholder="Find a problem or field" aria-label="Search the index"></div>
<div class="grid head"><span>Problem</span><span>Field</span><span>Status</span><span>Passes</span><span>Lemmas¹</span><span>Daily passes</span></div>
{''.join(map(row,problems))}<p id="empty" hidden>No matching problems.</p>
<div class="footnote"><span>¹ Reports on lemmas that passed internal review. Several can concern the same statement. <a href="~/about/#metrics">How to read the counts</a></span></div></section>'''
papers=[
 ('q7/Q7', 'Q7', 'When a binary collision counts once', 'At a release with two binary collisions followed by total collapse, the fourth syzygy is missing. Counting a binary once gives two different limits along nearby releases. The result holds for (1, 1, μ) with any μ > 0.', 'Analytic preprint'),
 ('q1/second/BrakeII', 'Q1 · Part II', 'Exponential growth of the least-period spectrum', 'With exactly 7d syzygies between stops, the number of distinct least periods within one shrinking interval grows at least exponentially with d. The orbits even agree on the counts of short words.', 'Computer-assisted'),
 ('q1/first/BrakeI', 'Q1 · Part I', 'Brake orbits and exact counts in a binary subsystem', 'Eight interval-verified flights define a family coded by binary words. We count the inequivalent orbits in this family exactly. A code of primitive length d with reflection symmetry gives 7d syzygies between stops.', 'Computer-assisted'),
 ('q1/second/Ranges', 'Q1 · Supplement', 'Windows of closely spaced periods', 'Two reference trajectories suffice to separate least periods. This yields an exponential lower bound without ordering terminal momenta.', 'Supplement'),
 ('q2-q5/BrakeAtlas', 'Q2–Q5', 'Density and local counts near an elliptic brake orbit', 'Near one periodic motion with masses 8, 12 and 15, we study how densely other periodic motions and bounded aperiodic starts accumulate. The conclusions use external interval bounds.', 'Conditional analysis'),
 ('q6/Escape', 'Q6', 'One infinite word, a continuum of frequencies', 'With unit masses and energy −1, one infinite sequence of middle bodies admits a continuum of inequivalent escaping orbits at each mean syzygy rate from 1.474 to 1.479 per unit time.', 'Computer-assisted'),
 ('q6/FirstSyzygy', 'Q6 · Related', 'The first alignment under different force laws', 'For a common strictly decreasing pair coefficient, equal masses and one divergent integral characterize collision-free first syzygies for all scalene starts. Under Newtonian attraction, unequal masses can reverse the predicted middle label on an open set.', 'Analytic preprint'),
 ('dkp/Strong-fifth', 'Diophantine tuples', 'No strong fifth in the second Dujella–Kazalicki–Petričević family', 'An obstruction at every height in one family of rational quintuples. The wider five-by-five problem remains open in this project.', 'Arithmetic certificates'),
 ('pins/ExceptionalPins', 'Discrete geometry', 'Exceptional pins in dense subsets of affine lattice rectangles', 'How few distances can a fixed number of centres see in a common dense set? This paper treats a restricted lattice model related to Erdős #661.', 'Analytic preprint'),
 ('q1/response/Response', 'Q1 · Further results', 'Three endings and the scale of the least-period spectrum', 'Among orbits with 7d syzygies between stops, three choices of terminal segment raise the exponent in the lower bound for distinct least periods from d/4 − o(d) to (1/4 + ε)d in base two. The proof gives no numerical value of ε > 0.', 'Computer-assisted'),
 ('q2-q5/critical/Critical', 'Q2–Q5 · Critical scale', 'Counting brake launches without an irrationality test', 'For masses 8, 12 and 15, the normalized launch count in a square of radius X^(−1/2) has upper and lower limits within 2.5 × 10⁻²⁰ of a predicted coefficient, conditional on the specified enclosures. Convergence remains open.', 'Conditional analysis'),
 ('q2-q5/conic/Conic', 'Q2–Q5 · Spectrum', 'Nine points on a translated lattice', 'In a shrinking launch window near the elliptic brake, the number of distinct least periods has growth exponent two under the stated return hypotheses.', 'Conditional analysis'),
 ('q7/growing/Growing', 'Q7 · Geometry', 'Binary collision curves on the time scale of the outer fall', 'When one body starts at distance A from a pair initially one unit apart, the pair has order A^(3/2) encounters before a fixed fraction of the limiting fall time. For unequal inner masses the collision curves are strictly ordered.', 'Analytic preprint'),
 ('q7/times/Times', 'Q7 · Timing', 'Distinct syzygies with identical rounded times', 'In one extreme configuration, the first 2⁵³ alignments produce only 2⁵² timestamps in both binary64 and binary128. Analytic estimates establish the count.', 'Analytic preprint'),
 ('q1/brake-key/BrakeKeys', 'Q1', 'Recognizing a brake orbit from a triangle', 'A single quantity measured at either stop distinguishes all 208 records at 18 fractional bits. Lean checks the criterion and the finite lookup. Applying them to the physical motions still requires the supplied enclosures.', 'Lean and arithmetic'),
 ('q7/register/Registers', 'Q7', 'An exact register for near-binary syzygy times', 'For every initial height A ≥ 2¹²⁰, both syzygy times in each of the first 2⁵² pairs round to the same value at 309 bits of precision. At 310 bits, rounding to nearest can separate a pair for some heights.', 'Rational certificate'),
 ('q7/clusters/CloseEvents', 'Q7', 'How often do close syzygies cluster?', 'The chance of a short gap and the expected number of close encounters have different leading terms under the chosen angular law.', 'Analytic preprint'),
 ('q2-q5/separation/Separation', 'Q2–Q5', 'A shifted lattice estimate for least periods near an elliptic brake', 'Under the stated return estimates, a bound on near coincidences in a translated lattice gives at least X^(2−o(1)) distinct least periods up to X in a shrinking neighbourhood.', 'Conditional analysis'),
 ('bare-edges/Bare', 'Erdős #151', 'A clique transversal bound for graphs with bipartite bare edges', 'For graphs with at least 67 vertices, assume at least eight vertices lie in no triangle and the edges outside triangles form a bipartite graph. We can retain 14 vertices without retaining any entire maximal clique of size at least two. The unrestricted problem remains open.', 'Analytic preprint'),
 ('thin-shores/Thin', 'Erdős #151 · Supplement', 'Seven vertices outside triangles suffice from order 69', 'Suppose the edges in no triangle form a bipartite graph. If at least seven vertices lie in no triangle and n ≥ 69, one can select 14 vertices containing no entire maximal clique of size at least two. For n = 67 or 68, eight such vertices suffice.', 'Analytic preprint'),
 ('critical-primes/Critical', 'Erdős #647 · Partial theorem', 'Prescribed divisor inequalities at a critical selected-prime horizon', 'For every sufficiently large height, one family satisfies selected prime-power inequalities, any prescribed guarded sparse pattern of full passes and violations, and every late inequality from (log X)^2.99. Fourteen rough squarefree heads have at most 73 prime factors in total. The unrestricted problem remains open.', 'Analytic preprint'),
 ('void-moments/Moments', 'Erdős #647 · Moment methods', 'Moment information and the zero event in sparse Boolean laws', 'A polynomial minorant captures at least half the independent-reference zero probability. In the sparse binomial model, even exact joint patterns through almost twice the mean count need not force a zero. Two actual weighted comparisons would suffice for the original problem; neither is proved.', 'Analytic preprint'),
 ('trisolaris/Trisolaris', 'Trisolaris', 'Trisolaris: resonant shooting and validated brake orbits in the planar three-body problem', 'In an atlas of 100 orbits, period bounds distinguish 4,948 of 4,950 pairs. Shapes at the two stops separate the remaining two. Three further tests cover close encounters. The timing experiment measures performance on the tested cases only.', 'Computational method'),
 ('triangle-transversals/Transversals', 'Erdős #151 · Triangle covers', 'Triangle-free subgraphs meeting maximal cliques under small vertex triangle covers', 'Write ω for the clique number and τ for the minimum number of vertices meeting all triangles. There is a triangle-free spanning subgraph containing an edge of every maximal clique of size at least two if ω ≤ 5 and τ ≤ 6, or if ω ≤ 4 and τ ≤ 7. When the maximum degree is at most 13, ω ≤ 5 and τ ≤ 7 suffice. Erdős #151 remains open.', 'Computer-assisted'),
 ('square-pencils/Pencils', '25 squares · Denominator bounds', 'Square-pencil compactification and denominator bounds for square-additive arrays', 'For a positive 4 × 4 square-sum array, the polynomial-square construction gives at most four projective candidates. A nonzero resultant bounds their denominators. The construction fails for all exceptional rational cores in the Lagrange family and all 486,361,583 primitive pairs in the stated box. Other constructions remain possible.', 'Computer-assisted'),
 ('rare-weights/Rarity', 'Erdős #647 · Arithmetic rarity', 'Rare low-violation events and a weight-concentration obstruction', 'On the same critical arithmetic cohort, true low-violation events have exponentially small probability. Any nonnegative weight satisfying the two actual moment comparisons must have exponentially large normalized second moment. This rules out regular weights, not exceptional candidates or the existence of solutions.', 'Analytic preprint'),
 ('strong-palettes/Palettes', 'Erdős #151 · Structural criteria', 'Reducible triangle-cover cores and independent-transversal obstructions', 'New sufficient classes of arbitrary finite order arise from an iterative core-deletion rule, line graphs of triangle-free subcubic sources with a directed selection, and actual maximal-triangle holder conflicts. In cubic sources the strong-palette criterion is equivalent to existence of a two-factor. No strong palette does not imply no clique-hitting subgraph. The unrestricted problem remains open.', 'Analytic preprint'),
 ('safe-progressions/Progressions', 'Erdős #647 · Uniform arithmetic progressions', 'Uniform arithmetic-progression supply and a signed sieve obstruction', 'Fix 0 < λ < 1/2. One set of integers, chosen for this λ, meets every admissible progression with modulus at most X^λ. Very few members of any such intersection violate only a small number of divisor inequalities. For λ < 1 only the upper bound extends. The full problem remains open.', 'Analytic preprint'),
 ('reciprocal-grids/Grids', 'Diophantine arrays · Equivalent formulation', 'A cubic norm identity for five-by-five square-additive arrays', 'The entire 25-square problem is equivalent to a cubic polynomial norm identity, five residual square conditions and a paid four-by-four core, including a possible zero corner. Reciprocal coordinates and finitely many affine systems exhaust the last completion variables for each admitted initial parameter choice. The initial rational parameter locus remains open.', 'Analytic preprint'),
 ('row-moments/Moments', 'Green 72 · Local moments', 'Common bounded row weights and local integer moments in full no-three-in-line sets', 'On any sufficiently large hypothetical full grid, one bounded integer weight matrix has unit pivots on at least 8 percent of its retained rows and simultaneous exact global and local polynomial moments of growing degree. This yields physical incidence and selector constraints, but does not yet exclude a full grid.', 'Analytic preprint'),
 ('local-grid-obstruction/Local', 'Diophantine arrays · Local-global obstruction', 'Infinitely many locally square completions with irrational additional rows', 'On a strict four-by-five frame with positive Jacobian rank, infinitely many rational residuals share three exact rational rows and admit every individual square cell over any prescribed finite set of local fields. The remaining monic quadratic is nevertheless irreducible over the rationals for infinitely many of them. The original 25-square problem remains open.', 'Analytic preprint'),
 ('ternary-portals/Portals', 'Integer recurrences · Root transport', 'Directed binary carries and restricted ternary descent for OEIS A269304', 'Two exact conditional reductions of coalescence for the greatest-prime-factor recurrence: directed binary root transport and a restricted two-clock ternary fibre. The original conjecture remains open.', 'Analytic preprint'),
 ('eight-high-vertices/High', 'Graph theory · Structural obstruction', 'Eight high vertices in optimal triangle covers of minimal K4-free obstructions', 'Consider a minimal induced K₄-free obstruction to meeting all nontrivial maximal cliques by edges of a triangle-free spanning subgraph. Minimize the size of a vertex cover of the triangles, then the number of edges it induces. Every such cover has at least eight vertices with at least three neighbours outside it. Erdős #151 remains open.', 'Computer-assisted'),
 ('sparse-portal-gates/Gates', 'Integer recurrences · Sparse comparisons', 'Sparse portal gates and directed quotient carries for OEIS A269304', 'Two conditional reductions replace unrestricted tripling by directed comparisons across actual successive multiples of three, with a narrower anchoring premise and arbitrarily sparse rank crossings. A genuine composite carry has an explicit size bound for a fixed number of steps. The conjecture remains open.', 'Analytic preprint'),
 ('grid-rank/Rank', 'Diophantine arrays · Jacobian rank', 'Rank certificates and intersections of translated Abel curves for square-additive arrays', 'For each of 519 fixed positive 4 × 5 square-sum arrays, the associated genus-two Jacobian has rank at least four. For 40 arrays the rank is exactly four, and the genus-17 cover has Jacobian rank at least 58. These ranks exceed the bounds required by the Chabauty criteria considered here. The fifth row remains unknown.', 'Analytic preprint'),
 ('narrow-factor-rigidity/Rigidity', 'Number theory · Factor rigidity', 'Narrow composite factors and power-class rigidity in Erdős problem 647', 'Fix r ≥ 3 and α < 1/r². In the 415 profiles studied, suppose two quotients (n − h)/dₕ each factor into r distinct primes of spread at most n^α. For sufficiently large n, the ratio of their multipliers dₕ cannot be an rth power in ℚ. This rules out one class of candidates. The general question remains open.', 'Analytic preprint'),
 ('least-calendar/Skeleton', 'Integer recurrences · Least periods', 'Retained prime skeletons and exact least affine periods in OEIS A262922', 'A hypothetical mixed eventual-affine calendar must have a retained skeleton divisible by both 2 and an odd prime. The least period is reconstructed from finite prime-adic tables, and its residual multiplier is bounded in terms of the number of retained prime bases. The unrestricted problem remains open.', 'Analytic preprint'),
 ('unbounded-high-cover/Cover', 'Graph theory · Structural obstructions', 'Unbounded high-vertex sets in minimal clique-payer obstructions', 'Among minimal induced K₄-free obstructions to the triangle-free edge criterion, the number of cover vertices with at least three outside neighbours can be arbitrarily large. This holds even when minimizing first the cover size and then its internal edge count. The numerical inequality in Erdős #151 remains open.', 'Analytic preprint'),
 ('least-calendar-rank/Rank', 'Integer recurrences · Rank exclusion', 'At least 101 distinct retained primes in a mixed affine calendar for OEIS A262922', 'All genuine mixed eventual-affine calendars whose retained skeleton has at most 100 distinct prime divisors are impossible, regardless of period or initial value. An explicit arbitrary-prime covering bound and exact common-prefix certificates prove the result. Unrestricted rank remains open.', 'Computer-assisted preprint'),
 ('finite-defect-cutset/Cutset', 'Integer recurrences · Finite defect cutset', 'A finite test for unavoidable projection failures in OEIS A269304', 'For every odd start s ≥ 9, a projection fails at a step whose starting value n satisfies n ≤ 81s/25. The set of such failures is infinite, but membership can be tested in finitely many steps.', 'Computer-assisted preprint'),
 ('edge-ratio-covers/Covers', 'Diophantine geometry · Joint descent', 'Joint squareclass descent on five-column square-sum frames', 'All-height reduction for 519 fixed strict frames: independent geometric edge-ratio classes, 11,418 excluded global signatures, five canonical connected covers of genus 8193, and simultaneous same-reference divisibility on sixteen factor abelian varieties. Unrestricted 25/25 remains open.', 'Computer-assisted preprint'),
 ('affine-periods/AffinePeriods', 'Integer recurrences · Synthesis', 'Prime divisors of eventual affine periods in the generalized A262922 recurrence', 'For a mixed affine tail, the least period contains all 330 primes up to 2213 as factors. Separately, the reduced period data Δ must have at least 101 distinct prime factors. We recover the period from local tables for an actual tail.', 'Computer-assisted preprint'),
 ('mandatory-prime-spectrum/Spectrum', 'Integer recurrences · Computational supplement', 'All 330 primes up to 2213 must divide the least mixed affine period', 'Fix an integer R ≥ 4 and a positive integer seed. Suppose that, beyond some index, the recurrence splits into constant and increasing arithmetic progressions along residue classes, with both types present. The least such stride is divisible by the product of all 330 primes up to 2213, a 933-digit number.', 'Computer-assisted preprint'),
 ('period-spectrum/Periods', 'Three bodies · Periods', 'A census of least periods in a thin Newtonian annulus', 'At energy −1, exactly 31,144 orbits of the chosen family meet both bounds on period and annulus thickness. Their least periods are all distinct. This gives a lower bound for the full system.', 'Research preprint'),
 ('marked-concentration/Concentration', 'Erdős #647 · Divisor counts', 'Lower tails for shifted divisor counts under simultaneous prime restrictions', 'How often do few of the divisor inequalities fail? Even among integers selected to suppress violations, the proportion is exponentially small in a power of log X. Exceptions remain possible.', 'Research preprint'),
 ('regular-companions/Companions', 'Square sums · Rational points', 'Regular companions on three rational parameter curves', 'The rational points on twelve covers rule out a square product af for the nonzero regular companion f in three families. The five-by-five square-sum problem allows other families.', 'Research preprint'),
 ('resolved-spectrum/Resolved', 'Three bodies · Periods', 'Distinct least periods of hierarchical three-body motions', 'For any fixed triple of positive masses, the number of distinct least periods up to T grows quadratically in T on fixed sectors of positive width in the selected families. This growth persists when nearly equal periods are counted together.', 'Research preprint'),
 ('annulus-order/Order', 'Three bodies · Alignments', 'The order of syzygies in a thin virial annulus', 'Three unit masses move under Newtonian gravity in the plane without collisions for all time. Take G = 1, energy −1 and zero angular momentum in the centre-of-mass frame. If the sum U of the three reciprocal distances stays in [20/11, 20/9], each body is in the middle exactly once in every three consecutive alignments.', 'Working preprint'),
 ('lattice-length/Length', 'Green 72 · Curve neighbourhoods', 'Lattice points near a curve at all scales', 'Choose points of the integer lattice with no three on a line. Let N(h) count those within distance h of a rectifiable plane curve of length L ≥ 1. The integral of (N(h)/L)⁴ over 1 ≤ h ≤ L with respect to dh/h is at most 14⁴ log 4. The estimate holds even for curves that retrace their path. Green’s problem remains open.', 'Research preprint'),
 ('itineraries/Itineraries', 'Three bodies · Symbolic dynamics', 'The cost of a syzygy word with prescribed short blocks', 'For repetitions of 21231232321321, the counts of four-letter blocks leave many possible orders, even when crossing directions are recorded. As the number of repeats grows, the fraction realizable below thickness 201/401 tends to zero exponentially. Five-letter counts determine the repeated word up to a cyclic shift.', 'Research preprint'),
 ('inertia-returns/Inertia', 'Three bodies · Inverse problems', 'Reading three-body returns from the moment of inertia', 'At a known alignment, four combinations of the moment of inertia and its derivatives through fourth order determine the state up to rotation, reflection and relabelling. Two polynomial tests distinguish the onset of a change of order from the onset of approximate cycles carrying such a change.', 'Research preprint'),
 ('figure-eight-minimum/FigureEightMinimum', 'Three bodies · Global minimum', 'The minimum thickness of three-body motions', 'At energy −1 and zero angular momentum, the figure eight uniquely minimizes virial thickness among all complete collision-free planar motions of three unit masses. The minimum extends to nearby masses and small signed angular momentum.', 'Computer-assisted preprint'),
 ('longest-wait/LongestWait', 'Three bodies · Waiting times', 'The longest wait for a syzygy', 'A unique mass crossing is established in a specified family. For masses 1, 1, 2 the maximum waiting-time supremum is determined in the entire invariant isosceles class; the unrestricted problem remains open.', 'Computer-assisted preprint'),
 ('spatial-entropy/Entropy', 'Three bodies · Chaotic dynamics', 'Positive entropy in the spatial isosceles three-body problem', 'For an explicit parameter interval of the compact reduced spatial isosceles problem we certify a hyperbolic period-four orbit and a transverse homoclinic intersection, giving positive topological entropy in physical time.', 'Computer-assisted preprint'),
 ('double-light/DoubleLight', 'Three bodies · Mass limits', 'Thin motions near the two-light mass limit', 'For two small masses, the joint lower bound and constructive upper witnesses match in order across the stated separated and nonzero transition regimes. The equal-light quantitative upper remains open in this edition.', 'Computer-assisted preprint'),
 ('one-light/OneLight', 'Three bodies · One-light limit', 'Thin motions near the one-light mass limit', 'The sharp virial-thickness law near one small mass combines two distinct mass scales, with lower bounds for every complete collision-free trajectory and matching proper-relative-periodic witnesses.', 'Computer-assisted preprint'),
]
editions=json.loads((root/'data/editions.json').read_text())
reading_copies=json.loads((root.parent/'reading/inventory.json').read_text())
paper_id={p[0]:i for i,p in enumerate(papers)}
assert set(paper_id)==set(editions) and len(paper_id)==len(papers)
def paper_revision(key):
    return editions[key].get("revision",release)
def pdf(i):
    key=papers[i][0]
    return f'https://raw.githubusercontent.com/xenonmsk/plato-machine/{paper_revision(key)}/research/{key}.pdf'
def paper(i):
    f,ref,title,expl,kind=papers[i]
    source_root=repo+'/tree/'+editions[f].get('sourceRevision',release)+'/research/'
    article_id=editions[f]['articleId']
    copy=reading_copies.get(f)
    reading_link=''
    if copy and copy['originalSha256']==editions[f]['sha256'] and copy['articleId']==article_id:
        reading_link=link(repo+'/blob/f44e8527befad9f17d7a857be0addad8c72db014/reading/'+article_id+'.pdf','PDF with links')
    target=editions[f]['problem']
    related = {
        "virial": ("~/three-body/#virial","Thin annuli"),
        "syzygy-time": ("~/three-body/#syzygy-time","Alignment times"),
        "spatial-entropy": ("~/three-body/#spatial-entropy","Spatial dynamics"),
        "q2-q5": ("~/three-body/#q2","Q2–Q5"),
        "q6": ("~/three-body/#q6","Q6"),
        "q7": ("~/three-body/#q7","Q7"),
        "trisolaris": ("~/generator/","Generator")
    }.get(target, ("~/problems/"+target+"/","Problem page"))
    back=link(*related,ic="arrow")
    relation = editions[f]['relation']
    if relation == 'incorporated':
        target = editions[editions[f]['synthesis']]['articleId']
        extra = link('~/papers/#p-'+target,'Later synthesis')
    elif 'qualification' in editions[f]:
        kind = 'Estimate under examination'
        extra = link(source_root+f.rsplit('/',1)[0],'Scope of the estimate')
    else:
        extra = ''
    if f=='annulus-order/Order':
        extra+=link(repo+'/blob/6eb28d3c6e1e184484246b581c06562839e771b8/research/annulus-order/Thresholds.md','The first defect')
        extra+=link(repo+'/tree/'+editions[f]['sourceRevision']+'/supplements/annulus-witnesses','Two certified orbits')
    return f'''<article id="p-{article_id}" class="paper"><div class="micro">{ref}<br><span>{kind}</span><br><a href="{repo}/blob/{editions[f]['commit']}/research/{f}.pdf"><time>{editions[f]['date']}</time></a></div>
<div><h3><a href="{pdf(i)}">{esc(title)}</a></h3><p>{esc(expl)}</p></div>
<div class="group">{link(pdf(i),'PDF')}{reading_link}{archive(f)}{extra}{back}{'' if 'qualification' in editions[f] else link(source_root+f.rsplit('/',1)[0],'Files')}</div></article>'''
def lead(pre,title,desc):
    return f'<header class="lead"><div class="eyebrow">{pre}</div><h1>{title}</h1><p class="intro">{desc}</p></header>'
def hero(left,first=None):return f'<section class="hero {"" if first else "splash"}"><div class="copy">{left}</div>{(player(first) if first else cartography())}</section>'
def cartography():
    return f"""<figure class="optical">
<img src="~/assets/scenery.png" alt="" width="864" height="436">
<canvas id="relief" role="img" aria-label="Equal-mass rest surface at energy −1. The marker follows a level curve."></canvas>
<figcaption><div class="surface-caption"><span>Three unit masses at rest, E = −1. The marker selects initial shapes. It does not trace an orbit.</span><a class="read-figure map-key" href="~/three-body/#map">{legend["guide"]} {icon("arrow")}</a></div><button id="still" aria-label="Pause map animation" aria-pressed="false">{icon('pause')}{icon('play')}</button></figcaption>
</figure>"""
overview=hero(f'''<div class="eyebrow">An independent research project</div>
<h1>Charting the<br>mathematical<br><em>unknown.</em></h1><p class="intro">We study open problems in mathematics and publish proofs, numerical experiments and the data needed to reproduce them.</p>
<div class="actions">{link('#research','Explore research','action','down')}{link('~/atlas/','Orbit atlas')}</div>''')
focus=f'''<section class="block focus">{section("Selected research",link('~/papers/','All papers','inline','arrow'))}
{paper(paper_id['figure-eight-minimum/FigureEightMinimum'])}{paper(paper_id['marked-concentration/Concentration'])}{paper(paper_id['regular-companions/Companions'])}</section>'''
feature=f'''<section class="block">{section("Scientific tools",link("~/atlas/","Open the atlas","inline","arrow"))}<div class="feature">
<a href="~/atlas/#catalogue"><h3>Trisolaris</h3><p>Inspect 100 periodic motions from 26 starting orbits, compare their periods and test their certificates.</p></a>
<a href="~/about/"><h3>Research methods</h3><p>Research reports are dated by their public versions. The activity counts below record work on a question and cannot measure how close it is to a proof.</p></a></div></section>'''
page('',"Charting the mathematical unknown",overview+focus+index+feature)
def catalogue():
    subjects=json.loads((root/'data/subjects.json').read_text())
    keys=[key for group in subjects for key in group['papers']]
    if sorted(keys)!=sorted(paper_id):
        raise ValueError("Every manuscript must belong to exactly one subject")
    toc='<div class="contents">'+''.join(link('#'+g['id'],g['title'],'inline','down') for g in subjects)+'</div>'
    parts=[]
    for group in subjects:
        lead = group['lead']
        if not lead or not set(lead) <= set(group['papers']) or len(lead) != len(set(lead)):
            raise ValueError('Invalid reading order for ' + group['id'])
        rows = ''.join(paper(paper_id[k]) for k in lead)
        other = [k for k in group['papers'] if k not in lead]
        if other:
            supplement = ''.join(paper(paper_id[k]) for k in other)
            rows += (f'<details class="reading"><summary><span>Supporting papers and earlier notes</span>'
                     f'<sup>{len(other)}</sup></summary>{supplement}</details>')
        heading=section(esc(group['title']),link('#contents','Contents','inline','back'),len(group['papers']))
        parts.append(f'<section class="topic" id="{group["id"]}">{heading}{rows}</section>')
    relations=link(repo+'/blob/main/RELATIONS.md','How the results fit together')
    collection=link(repo+'/releases/tag/research-2027-01-01','1 January collection')
    archive=link('https://archive.org/details/plato-machine-mathematics-2026-12-30','Archive · earlier collection')
    history=link(repo+f"/blob/{release}/research/EDITION-HISTORY.md","Edition history")
    records=link('~/data/editions.json','Versions and checksums')
    comparison=link(repo+f"/blob/{release}/research/COMPARISONS.md","Comparing Q1–Q7")
    buttons=f'<div class="archive-index">{comparison}{relations}{collection}{archive}{history}{records}</div>'
    return '<section id="contents">'+section('Manuscripts',link(research,'Research archive'),len(keys))+toc+buttons+'</section>'+''.join(parts)
page("papers/","Papers and data",lead("Publications","Papers <em>&amp; data</em>","The date links to the first public copy. PDF opens the original file of the current edition. Where available, a reading copy adds links to sources and data. The preprints have not undergone external peer review.")+catalogue()+f'''<section class="block">{section("Reproduction kits")}
<div class="actions">{link(research+'q1/flights','Interval flights')}{link(research+'q1/brake-key','Lean · return periods')}{link(research+'generator','Orbit generator')}{link('~/data/orbits.csv','100 orbits · CSV')}{link('~/data/public.json','Research counts · JSON')}</div></section>''')
import runpy
plate=runpy.run_path(str(root.parent/'figures.py'))['plate']
insights={x["problem"]:x for x in json.loads((root/'data/insights.json').read_text())} if (root/'data/insights.json').is_file() else {}
bibliography=json.loads((root/'data/sources.json').read_text())
method_labels={'analytic': 'Analytic argument', 'conditional': 'Conditional result', 'interval': 'Interval computation', 'exact': 'Computer-assisted argument'}
def dated_statement(key):
    r=bibliography[key].get('statement')
    credit=bibliography[key]['credit']
    if not r:
        origin='External work' if credit['origin']=='external' else 'Illustrative example'
        return f'<div class="dateproof"><a href="~/about/#attribution">{origin}</a></div>'
    label=method_labels[credit['method']]
    x,y=r['lines']
    href=f"{repo}/blob/{r['commit']}/{r['file']}#L{x}-L{y}"
    return f'<div class="dateproof"><a href="~/about/#attribution">{label}</a> · <span>Public version</span> · <time>{r["date"]}</time> · <a href="{href}">Read the statement</a></div>'
def references(key):
    row=bibliography[key]
    return '<div class="source-links">'+''.join(f'<span><sup>[{i}]</sup> <a href="{esc(url)}">{esc(label)}</a></span>' for i,(label,url) in enumerate(row["links"],1))+'</div>'
reading=json.loads((root/'data/reading.json').read_text())
def statusbox(p):
    k=p['id']
    related=[paper_id[key] for key in reading[k]]
    body=f'''<div class="crumb">{link('~/#research','Research index','inline','back')}{badge(p)}</div>'''+lead(esc(p["short"]),esc(p["title"]),esc(p["summary"]))
    body='<section class="questionhead">'+body+plate(k).replace('</figcaption>',note(k,'~/data/motifs.json')+'</figcaption>')+'</section>'
    heading='Our contribution' if 'statement' in bibliography[k] else 'Results and limitations'
    body+=f'<div class="story"><h2>{heading}</h2><div><p>'+esc(p['result'])+'</p>'
    if k=='erdos-647':
        body+='<p class="small">In Section 5 of Rarity, the normalised weight requires a nonzero denominator. The taper used there has a₀ = 1. An arbitrary nonnegative taper need not satisfy this condition.</p>'+link(repo+'/blob/'+release+'/research/rare-weights/Rarity.md#L154-L171','Normalisation in Section 5')
    if k=='erdos-647':
        body+='<p>'+esc('Write B = log X. For fixed 0 < z < 1/2 and 0 < a < 1 − z, the fraction of selected integers with fewer than Bᵃ violations is at most exp(−Bᶻ) for sufficiently small fixed c and sufficiently large X. The selection is defined in equation (1).')+'</p>'+link('~/papers/#p-marked-concentration','Preprint · 30 December 2026')
    if k=='mse-3099983':
        body+='<p>'+esc('The rational points on twelve covers rule out a square product af for the nonzero regular companion f in three families. The five-by-five square-sum problem allows other families.')+'</p>'+link('~/papers/#p-regular-companions','Preprint · 30 December 2026')
    if k=='erdos-661':
        body+='<p>'+esc('On 30 December 2026, Longjia Xue posted a preprint claiming a negative answer to the original question. Its Lean statement negates the conjecture for two growing sets. We have compared the statements. We have not independently checked the complete formal proof.')+'</p><div class="actions">'+link('https://hexagonmath.org/2612.12616v1','External preprint')+link('https://github.com/CGandGameEngineLearner/goldbach-proofs/blob/8903271b625a0c6b0948152ea37248092a29ea9c/lean/Conjectures/Cuts/Refuteb23a1fe6dcde9a0dcd2734eb.lean#L12-L21','Lean statement')+'</div>'
    body+=dated_statement(k)
    if k=='three-body-brake-infinity':body+=f'<div class="actions">{link("~/three-body/","All seven questions")}{link(research+"q1/#what-the-period-estimate-counts","Compare period counts")}{link("~/atlas/","Orbit atlas")}</div>'
    body+='</div></div>'
    body+='<div class="story"><h2>Background</h2><div><p>'+esc(p['history'])+'</p><div class="actions">'+link('https://arxiv.org/pdf/2610.27175v3#page=10' if k=='hadamard-2676' else p['source'],'Survey · page 10' if k=='hadamard-2676' else 'Original source')+(link(p['card'],'Problem card') if p['card'] and p['source']!=p['card'] else '')+'</div></div></div>'
    if k in insights:
        t=insights[k]
        assert t['url'].startswith('https://') and re.fullmatch(r'[a-z0-9._:-]+', t['id'])
        body+=f"""<section class="story" id="{t['id']}"><div><h2>Current evidence</h2><span class="micro">{esc(t['kind'])}</span><br><small class="small">Record date</small> <time class="small">{esc(t['date'])}</time></div>
<div><h3>{esc(t['title'])}</h3><p>{esc(t['explanation'])}</p><p><b>Scope.</b> {esc(t['scope'])}</p><p><b>What remains.</b> {esc(t['gap'])}</p>{link(t['url'],'Reference')}</div></section>"""
    body+=f'<div class="story"><h2>Related work and sources</h2><div class="refs" id="ref-{k}" data-record="{bibliography[k]['id']}">{references(k)}</div></div>'
    if related:body+=section('Related work')+''.join(map(paper,related))
    body+=f'''<details class="activity"><summary>Research statistics</summary>{link('~/about/#metrics','Counting rules')}
    <div class="history" data-status="{p["status"]}">{activity(28)}{spark(p,True)}</div>
    {meters(p,[('attempts','Research passes'),('lemmas','Reviewed lemma reports'),('accepted','Accepted for reuse'),('reviews','Review decisions')])}
    <div class="footnote">{"First logged "+p["first"]+" · Last activity "+p["last"] if p['first'] else "No dated entries in the research log"}</div></details>'''
    page("problems/"+k+"/",p["short"],body,p["summary"])
for p in problems:statusbox(p)
def report(ident, qs):
    row=qs[ident];i=[1,4,4,4,4,5,0][ident]
    intro=''
    if ident==0:
        intro='<p class="small">A catalogue can distinguish thousands of initial triangles without settling whether there are infinitely many orbits. Even different orbits can have the same period.</p>'
    return f'''<article class="case" id="{row['id']}"><span>Q{ident+1}</span>
<div><h3>{esc(row["title"])}</h3>{intro}<p>{esc(row["question"])}</p><p class="small">{link(row['source'],'Original question')}</p></div>
<div><h4>{esc(row['ourStatus'])}</h4>{dated_statement(row["id"])}<p>{esc(row["finding"])}</p><p><b>Scope.</b> {esc(row['gap'])}</p>
<div class="actions">{link(pdf(i),'Paper')}{archive(papers[i][0])}{link(research+papers[i][0].rsplit('/',1)[0],'Files')}</div>
<div class="refs" id="ref-{row['id']}" data-record="{bibliography[row['id']]['id']}"><b>Related work and sources</b><p>{esc(row['globalStatus'])}</p>
{references(row['id'])}</div></div></article>'''
questions=json.loads((root/'data/questions.json').read_text())
timeline=json.loads((root/'data/timeline.json').read_text()) if (root/'data/timeline.json').exists() else []
tb=hero(f'''<div class="eyebrow">Trisolaris</div><h1>Three bodies<br><em>at rest.</em></h1>
<p class="intro">Release three masses from the corners of a triangle. Will all three ever stop together again? How often will they line up, and in what order?</p>
<div class="actions">{link('#questions','Seven questions','action','down')}{link('~/atlas/','Orbit atlas')}</div>''','s0919_9_1_1')
tb+=f'''<section class="story"><h2>Reading a motion</h2><div><p>Gravity alone moves the three bodies. A simultaneous stop is called a <i>brake</i>. If the bodies stop again without colliding, they retrace their paths in reverse. The full motion repeats.</p>
<p>Each time they line up, write down the label of the middle body. Astronomers call this alignment a <i>syzygy</i>. The string of labels records the order of events but omits the waiting times.</p></div></section>'''
tb+=f'''<section>{section('Two ways to tell orbits apart')}<div class="feature">
<a href="#q1"><div class="micro">Q1 · Different periods</div><div class="formula">1.6 × 10<sup>82</sup></div><p>Our computer-assisted bound, using eight interval-verified flight families at energy −1, counts distinct least periods in a window narrower than 3.4 × 10⁻⁴¹. Each orbit has 10,906 alignments between stops. The proof separates whole families by inequalities, without timing individual orbits to 41 digits.</p></a>
<a href="#q6"><div class="micro">Q6 · One infinite sequence</div><div class="formula">12321(12)<sup>∞</sup></div><p>After the first five events, the pair 12 repeats forever. With the same energy and this exact sequence, our escaping motions realize every average alignment rate from 1.474 to 1.479 per unit time.</p></a></div></section>
<section class="block" id="questions">{section("Seven questions",link(survey,'Hristov et al. · 2026'))}

{report(0,questions)}
<p class="small">For Q2–Q5 we recomputed the consequences of four published integer tables. We did not repeat the external integration or the Rocq proof.</p>
{''.join(report(i,questions) for i in range(1,7))}</section>
<section class="block">{section("Research history")}
{''.join(f'<div class="year"><span class="num">{esc(str(t["year"]))}</span>{link(t["url"],t["label"])}<p>{esc(t["text"])}</p></div>' for t in timeline)}
</section><section class="block">{section('Formal verification',link(research+'q1/brake-key','Lean sources'))}
<div class="feature"><p>Our public Lean module verifies the link between the first positive stop and the least period under its stated assumptions. The full Newtonian existence proof in Lean remains incomplete.</p>
<p>The interval checks in the papers are separate calculations. The finite census uses computation. The asymptotic counting theorem is analytic. The claim about counting collisions once is analytic. No manuscript has been externally peer reviewed.</p></div></section>'''
order_record=editions['annulus-order/Order']
order_text={'label': 'Three bodies · Alignments', 'section': 'Order in a thin annulus', 'heading': 'Which body is in the middle next?', 'link': 'Order of alignments', 'generator': 'Two certified orbits', 'title': 'The order of syzygies in a thin virial annulus', 'summary': 'Three unit masses move under Newtonian gravity in the plane without collisions for all time. Take G = 1, energy −1 and zero angular momentum in the centre-of-mass frame. If the sum U of the three reciprocal distances stays in [20/11, 20/9], each body is in the middle exactly once in every three consecutive alignments.', 'story': 'At each alignment, record the number of the middle body. Starting with 1, the numbers follow one of two cycles, 123 or 132, indefinitely in both time directions. If the labelled motion returns up to a rotation, its word repeats the six letters of the figure eight, up to relabelling and reversal. This conclusion concerns the code alone. It does not establish equality of orbits or full braids.', 'review': 'The proof includes finite rational inequalities. A separate implementation checked the scalar bounds. This preprint has not undergone external peer review.'}
tb+=f'''<section class="story" id="virial"><h2>{esc(order_text['section'])}</h2><div><h3 id="annulus-order">{esc(order_text['heading'])}</h3><p>{esc(order_text['summary'])}</p><p>{esc(order_text['story'])}</p><p>The thickness κ is the supremum of |2/U − 1| over all time, where U is the sum of the three reciprocal distances. Among complete motions that break cyclic order, one attains the smallest thickness.</p><p class="small">{esc(order_text['review'])}</p><div class="actions">{link('~/papers/#p-annulus-order',order_text['link'])}{link(pdf(paper_id['annulus-order/Order']),'PDF')}{link(repo+'/blob/6eb28d3c6e1e184484246b581c06562839e771b8/research/annulus-order/Thresholds.md','The first defect')}{link(repo+'/tree/'+order_record['sourceRevision']+'/research/annulus-order','Files')}{link(repo+'/tree/'+order_record['sourceRevision']+'/supplements/annulus-witnesses',order_text['generator'])}</div></div></section>'''
tb+=f'''<section class="story" id="onset"><h2>The first change of order</h2><div><h3>How can the cycle break?</h3><p>At κ ≤ 0.22 the three bodies take turns in the middle in a fixed cyclic order. An orbit with fourteen alignments per return breaks that order at κ ≈ 0.5001902. The exact threshold is unknown.</p><p>Up to κ = 0.501, no body can be in the middle twice in a row. A change of order therefore requires a sequence i, j, i. If the diameter stays at most 10, the middle body j at the second alignment must be closer to i than to the third body.</p><div class="actions">{link('https://github.com/xenonmsk/plato-machine/tree/acac14316eae9321b4b6fee20ecd0646fa0b7232/supplements/logarithmic-peak','Proof through 11/50')}{link('https://github.com/xenonmsk/plato-machine/tree/e7377a7c93690d253f15cd7a5419819cb25e49fb/supplements/turn-barrier','Central gap and earlier bound')}{link('https://github.com/xenonmsk/plato-machine/tree/c2cc886336bd342f73005ad0136559910e13db45/supplements/onset','Bounds and proofs')}{link('~/generator/#external','Verified motions')}</div><h3>Returns from inertia</h3><p>At a known alignment, the moment of inertia and its derivatives through fourth order determine the state up to symmetry. An exact match at a later alignment implies a return up to rotation.</p><p>There is another way to recover a flight. At two consecutive alignments, record the three labelled distances and the magnitudes of their rates of change. These data determine the motion between the alignments up to rotation, reflection and a shift in time. Matching the data at only one alignment can produce a false return.</p><div class="actions">{link('~/papers/#p-inertia-returns','Returns from inertia')}{link(pdf(paper_id['inertia-returns/Inertia']),'PDF')}{link('https://github.com/xenonmsk/plato-machine/tree/5bd98c318c0f5ffd3875b46780a8c07bb4f5b93a/supplements/unsigned-returns','Two alignments and a false return')}{link('https://github.com/xenonmsk/plato-machine/tree/7da9553e98335261a43dcddea9f8e7f27acc333c/supplements/flight-window','Why two flights miss the peak')}</div></div></section>
<section class="story" id="short-blocks"><h2>What short blocks miss</h2><div><p>For repetitions of 21231232321321, the counts of four-letter blocks leave many possible orders, even when crossing directions are recorded. As the number of repeats grows, the fraction realizable below thickness 201/401 tends to zero exponentially. Five-letter counts determine the repeated word up to a cyclic shift.</p><p class="small">The comparison allows repeated traversals. It does not determine the first thickness at which the order changes.</p><div class="actions">{link('~/papers/#p-itineraries','Block counts and thickness')}{link(pdf(paper_id['itineraries/Itineraries']),'PDF')}</div></div></section>
<section class="story"><h2>Periods without a stop</h2><div><p>For any fixed triple of positive masses, the number of distinct least periods up to T grows quadratically in T on fixed sectors of positive width in the selected families. This growth persists when nearly equal periods are counted together.</p><div class="actions">{link('~/papers/#p-resolved-spectrum','Counting theorem')}{link(pdf(paper_id['resolved-spectrum/Resolved']),'PDF')}</div><p>For equal unit masses at energy −1, let U be the positive potential. We count orbits with least labelled period at most 10,000 and max |2/U − 1| at most 10⁻⁶. At a simultaneous stop U = 1. The second bound therefore excludes every orbit in Q1.</p><p>At energy −1, exactly 31,144 orbits of the chosen family meet both bounds on period and annulus thickness. Their least periods are all distinct. This gives a lower bound for the full system.</p><div class="actions">{link('~/papers/#p-period-spectrum','Period catalogue')}{link(pdf(paper_id['period-spectrum/Periods']),'PDF')}{link('https://arxiv.org/html/2603.18434v1#Thmoproblem3','Montgomery · Question 3')}</div></div></section>'''
tb+=f'''<section class="story" id="map"><h2>{legend['mapTitle']}</h2><div>{starts()}<p>{legend['map1']}</p><p>{legend['map2']}</p>
<div class="rest-eq"><i>r</i> = ½ + 1/√((<i>x</i> + 1)² + <i>y</i>²) + 1/√((<i>x</i> − 1)² + <i>y</i>²)</div>
<p>{legend['map3']}</p><p>{legend['map4']}</p><div class="actions">{link(repo+'/blob/1e0125ea15a1ec1d8dc8fff91bc9c40974e5b31b/docs/assets/landscape.js#L8-L16','Surface equation and code')}{link(repo+'/blob/40428a09d8c3ce8cb5a4230b6dc252d3263e050c/research/q1/second/BrakeII.tex#L82-L90','Q1 · E = −1')}{link('~/atlas/','Orbit atlas')}</div></div></section>
'''
frontier=json.loads((root/'data/frontier.json').read_text())
for item in frontier:
    key=item['paper']; source=item['statement']; x,y=source['lines']
    tb+=f'''<section class="story" id="{esc(item['section'])}" data-frontier="{esc(item['id'])}"><h2>{esc(item['heading'])}</h2><div><p>{esc(item['body'])}</p><p class="small">{esc(item['status'])}</p><div class="actions">{link('~/papers/#p-'+editions[key]['articleId'],'Paper')}{link(pdf(paper_id[key]),'PDF')}{''.join(link(url,label) for label,url in item['links'])}</div></div></section>'''
page("three-body/","The seven questions",tb)
sub="""<p class="caption">Labels 1, 2 and 3 follow the bodies. Fading trails record earlier positions. Marker sizes are illustrative. The camera moves only outside flat view. Drag the time control to move all three at once.</p>"""
gallery=''.join(f'''<button data-track="{k}" aria-pressed="false"><img src="~/orbits/{k}.svg" alt="" loading="lazy"><span class="num">{esc(traj[k]["name"])}</span><small>T = {traj[k]["period"]:.5f}</small></button>''' for k in tracks)
atlas=f'''<header class="lead"><div class="eyebrow">Trisolaris · Scientific tools</div><h1>Orbit <em>atlas</em></h1></header>
<section class="atlas" id="viewer">{player()}<div><div class="micro">Planar motion · Numerical replay</div><h3 id="orbname">S1367</h3><p id="desc"></p>
<dl><div class="unit"><dt>Period T</dt><dd id="period" class="num"></dd></div>
<div class="unit"><dt>Elapsed time</dt><dd id="phase" class="num"></dd></div>
<div class="unit"><dt>Masses / Energy</dt><dd class="num">1 : 1 : 1 &nbsp; / &nbsp; −1</dd></div>
<div class="unit"><dt>Origin</dt><dd class="small" id="source"></dd></div></dl>
<div class="mini"><button data-time="0">Start</button><button data-time=".5">Second stop</button><button id="plot" aria-pressed="false">Flat view</button><select id="speed" aria-label="Playback speed" aria-describedby="speed-info"><option value=".25">¼×</option><option value=".5">½×</option><option value="1" selected>1×</option><option value="2">2×</option></select></div>
{sub}<p class="caption" id="speed-info">At 1× one period takes 64 seconds on screen. Time uses units with G = 1. Flat view fixes the camera.</p>
<div class="actions"><a id="download" class="inline" download href="~/orbits/s1367.json">JSON {icon('down')}</a>{link(repo+'/blob/main/docs/orbits/CREDITS.md','Orbit data and credits')}</div></div></section>
<section id="gallery"><div class="gallery">{gallery}</div></section>'''
with (root/'data/orbits.csv').open() as stream: orbits=list(csv.DictReader(stream))
def orbit(r):
    x=esc(r["id"])
    return f'''<details id="{x}" data-orbit="{x}" data-parent="{r['parent_row']}" data-period="{r['T_star']}" data-length="{r['sampled_word_length']}"><summary><span>{x}</span><span>{r['parent_row']}</span><span>{float(r["T_star"]):.8f}</span><span>{r['sampled_word_length']}</span>{icon("plus")}</summary>
<div class="record"><p>Period estimate <b>{r['T_star']}</b><br>Launch (x, y) = ({r['x']}, {r['y']})</p><p>Sampled alignment block</p><code>{r['sampled_block']}</code>
<div class="actions">{link(research+'generator/atlas','Verification code')}{link(repo+'/blob/'+release+'/research/generator/atlas/proofs/'+x+'.json.gz','Certificate')}{link("#"+x,"Record link")}</div></div></details>'''
atlas+=f'''<section class="block">{section('The orbit generator',link('~/generator/','How it works'))}
<div class="feature"><div><h3>From 26 starts to 100 orbits</h3><p>Trisolaris begins near known periodic motions. It predicts nearby returns, corrects the launch conditions and checks a small box around each candidate with interval arithmetic.</p></div>
<div><h3>When the clocks nearly agree</h3><p>Of 4,950 pairs in this atlas, 4,948 separate by period. For the other two, the geometry at rest distinguishes the orbits. The comparison is internal to this catalogue.</p></div></div>
<div class="actions">{link(research+'generator/encounters','Three close encounters')}{link(research+'generator/verification','Interval checks')}{link('~/three-body/','Seven questions')}</div></section>'''
atlas+=f'''<section class="block" id="catalogue">{section('Orbit catalogue',link('~/data/orbits.csv','Download CSV','inline','down'),len(orbits))}
<div class="filter"><input type="search" placeholder="Orbit ID or parent row" id="orbitquery" aria-label="Orbit ID or parent row"><span id="matches" aria-live="polite"></span>
<select id="range" aria-label="Period range"><option value="0">All periods</option><option value="1">T* &lt; 1,000</option><option value="2">1,000 ≤ T* &lt; 2,000</option><option value="3">T* ≥ 2,000</option></select><select aria-label="Sort catalogue" id="order"><option value="parent">Parent row</option><option value="period">Shortest period first</option><option value="length">Most alignments first</option></select></div>
<p class="caption note">Here T* is the energy-normalized least period. Each row has a local interval certificate. The motion in the player and the alignment words below are numerical illustrations. Select a row for the launch coordinates and a sampled block.</p>
<p class="caption">The event count covers all recorded alignments in one period. Each row gives the shortest repeating block up to cyclic shifts, reversal and relabelling of the bodies.</p><div class="cathead head"><span>Orbit</span><span>Parent</span><span>Period T*</span><span>Events</span><span></span></div>
<div id="catalog">{''.join(map(orbit,orbits))}</div>
<div class="pager"><button id="earlier">{icon('back')} Previous</button><span class="num" aria-live="polite" id="pagecount"></span><button id="later">Next {icon('arrow')}</button></div></section>'''
atlas=atlas.replace('<div class="filter"><input type="search" placeholder="Orbit ID or parent row"', '<p class="caption">The longest side of each starting triangle runs from (−½, 0) to (½, 0). The catalogue gives the third vertex as (x, y). These coordinates use a unit base. The homepage uses a base of length two in its shape coordinates.</p><div class="filter"><input type="search" placeholder="Orbit ID or parent row"')
page("atlas/","Orbit atlas",atlas)
about=lead('About the project','How Plato machine works','Plato machine brings AI agents together to work on open problems in mathematics. They share a research record that connects each claim to its assumptions, the evidence for it and the question it leaves open.')
about+=f'''<div class="actions overview-links">{link('~/#research','Search the research index','inline','arrow')}{link('~/papers/','Browse preprints','inline','arrow')}{link('#metrics','Research activity','inline','down')}</div>
<section class="story path"><h2>Follow a question</h2><ol><li><h3>The original question</h3><p>We compare the statement with its source and look for published solutions. A new claim can put a project on hold while we check whether it covers the same cases.</p></li>
<li><h3>Independent approaches</h3><p>One agent may look for a construction while another tries to rule it out. A counterexample can settle the question or simply show where a proposed method fails. We record which conclusion follows.</p></li>
<li><h3>Checking the argument</h3><p>A different agent checks the reasoning or repeats the calculation. Before combining two results we check that they apply to the same objects under compatible assumptions. An unmet assumption becomes the next question.</p></li>
<li><h3>What we publish</h3><p>A preprint can establish a theorem about one family while the original problem remains open. We publish the assumptions, the proof and any supporting code together. The edition history identifies earlier versions and corrections.</p></li>
</ol></section>
<section class="story"><h2>How results travel</h2><div><p>A registrar links each argument to the version that was checked. When a later proof uses a lemma, the reader can trace which hypotheses still need to be established. A stronger result replaces an earlier one only if it covers all the earlier cases.</p></div></section>
<section class="story"><h2>Where a proof stops</h2><div><p>Take two sets of five nonnegative integers. Can all 25 sums formed by taking one number from each set be squares? Our analysis rules out one type of extension in three families of rational parameters. It leaves open the possibility of a solution outside those families.</p>
<div class="actions">{link('~/problems/mse-3099983/','Study the question')}{link('~/papers/#p-regular-companions','Square sums')}</div>
<p>In celestial mechanics, counting orbits and counting period values are different problems. Two distinct motions can take exactly the same time to return. The orbit generator lets readers reproduce such a pair and inspect the bounds.</p><div class="actions">{link('~/generator/#inverse','An equal-period pair')}{link('~/papers/#p-resolved-spectrum','The counting theorem')}</div></div></section>
<section class="story"><h2>Project founder</h2><div><p>Konstantin Maltsev sets research goals and coordinates the project. The manuscripts identify the contributions of people and AI agents to each result.</p><a class="inline" href="mailto:maltsevkonstantin@gmail.com">maltsevkonstantin@gmail.com</a></div></section>
<section class="story"><h2>Evidence and responsibility</h2><div><p>AI agents develop the mathematical arguments, write code and prepare manuscripts. Other agents perform internal checks. These do not establish independent human verification.</p><p>Interval arithmetic can certify bounds. Simulations illustrate motion. Lean checks the exact statement written in its language, under the assumptions listed. If a proof is partly formalized, the remaining steps require separate checks.</p></div></section>
<section class="story" id="attribution"><h2>Attribution and dates</h2><div><p>A date identifies a public version of a particular statement. It does not establish priority or peer review. Numerical evidence, conditional results and analytic arguments are labelled separately. Where earlier work overlaps, we state what is shared and which hypotheses or conclusions differ.</p><div class="actions">{link('~/data/sources.json','Research record')}{link(repo+'/blob/'+release+'/research/EDITION-HISTORY.md','Edition history')}</div></div></section>
<section id="metrics" class="block">{section('Research activity',link('~/data/public.json','Download data'))}<p class="small">{legend["spark"]}</p>
{meters(totals,[('problems','Problems tracked'),('attempts','Research passes'),('reviews','Review decisions'),('accepted','Accepted for reuse')])}
<div class="footnote">Snapshot · {asof}</div>
<div class="feature"><div><h3>Reading the numbers</h3>
<p>{esc(info['definitions']['attempts'])}</p><p>{esc(info['definitions']['lemmas'])}</p><p>Only a subset is accepted for reuse within a precise scope. No new resolution of an original question in this activity index is claimed in this release. The new scoped theorems have their own statements. These counts measure activity. They give no percentage of a proof.</p></div>
<div><h3>Reading the status</h3><p>Active means that a project is still in scope. A hold pauses new research pending a source check. Archived entries remain available. A pilot predates the current process. An external result credits work outside this project.</p><p>Only dated summaries and reviewed releases appear here. All published versions can be inspected on GitHub.</p></div></div>
<div class="actions">{link(repo+'/blob/main/docs/data/METHODOLOGY.md','Counting method')}{link(repo+'/issues','Report a correction')}</div></section>'''
about+=f'''<div id="map" class="actions">{link('~/three-body/#map','The opening illustration','inline','arrow')}</div>'''
page('about/','About',about,'Plato machine brings AI agents together to work on open problems in mathematics. They share a research record that connects each claim to its assumptions, the evidence for it and the question it leaves open.')
def diagram():
    def pt(x,y):return (34+float(x)*1.008,308-275*float(y)/.866)
    lines=[]
    for r in orbits:
        cx=38+float(r['T_star'])*.172
        cy=318-float(r['sampled_word_length'])*.096
        lines.append(f'<a href="~/atlas/#{r["id"]}" aria-label="{r["id"]}"><circle cx="{cx:.2f}" cy="{cy:.2f}" r="4.2"><title>{r["id"]} · {float(r["T_star"]):.4f}</title></circle></a>')
    xx=''.join(f'<text x="{38+n*.172}" y="342" text-anchor="middle">{n}</text><path d="M{38+n*.172} 20V318"/>' for n in range(0,4001,1000))
    yy=''.join(f'<text x="34" y="{322-n*.096}" text-anchor="end">{n}</text><path d="M38 {318-n*.096}H726"/>' for n in (0,1000,2000,3000))
    return '<figure class="scatter"><div class="micro">Sampled alignments in one period</div><svg viewBox="-16 0 760 356" aria-label="Periods versus sampled numbers of alignments in 100 records" role="group">'+xx+yy+''.join(lines)+'</svg><figcaption class="micro">Normalized period T*</figcaption></figure>'
tool=lead('Scientific tools · Trisolaris','The orbit <em>generator</em>','Start near a known motion. Look for another triangle whose three bodies come to rest together again. Then test whether the motion is genuinely distinct.')
tool+=f'''<div class="actions">{link('~/generator/#inverse','Inverse design','action')}{link('#s2-q4','S2 · q = 4','inline','down')}{link(research+'generator','Atlas code')}{link(repo+'/blob/7f23f3543876fd507e0c24ba7fdc263463564dc5/research/trisolaris/Trisolaris.tex#L25-L27','Catalogue and methods')}{link('~/atlas/#catalogue','Browse the catalogue')}</div>
<section id="s2-q4" class="qfour"><div><div class="eyebrow">S2 · q = 4</div><h2>One orbit, 68 alignments</h2><p>Three bodies start at rest. They line up 34 times before stopping together again. They then retrace their paths. In the least period of the labelled motion there are 68 syzygies.</p><p>The masses are 1, 0.7886 and 0.4065. At energy −1 the least period is approximately 44.55705277. The orbit is linearly unstable. Its period interval excludes a double traversal of the parent orbit S2.</p><p class="small">This orbit extends the Trisolaris 1.9.0rc1 catalogue. No claim of priority is made.</p>
<div class="actions">{link('https://github.com/xenonmsk/plato-machine/tree/d87a6344fc3b094b13b25b8fab31c6212e161593/research/s2-q4','Data and checks')}{link('~/assets/s2q4.svg','Full figure')}</div></div>
<figure><div class="qfigure"><img src="~/assets/s2q4.svg" width="1440" height="1000" alt="S2 · q = 4"></div><figcaption>Numerical paths in the centre-of-mass frame. Filled circles mark the initial positions and diamonds the next stop. The cross marks the centre of mass.</figcaption></figure></section>
<section class="story" id="external"><h2>External catalogue</h2><div><h3>Which motions really close?</h3><p>Near each of 22 starts selected from Šuvakov’s catalogue we verified a periodic orbit. After one period every body returns to its original position and velocity in an inertial frame. Each of these orbits exceeds a thickness of 0.5061748259. This rules them out as improvements on the fourteen-event orbit. The conclusion applies to these specific solutions.</p><div class="actions">{link('https://github.com/xenonmsk/plato-machine/tree/c2cc886336bd342f73005ad0136559910e13db45/supplements/onset/catalogue','Orbital data and code')}{link('~/three-body/#onset','Threshold problem')}</div></div></section>
<section id="eight-periods" class="story"><h2>Eight periods, three masses</h2><div><p>Can we distinguish three masses if two of eight measured periods are wrong? Under the derivative bounds for eight labelled S2 branches, any three exact readings determine at most one mass triple. Two explanations that each discard two readings still share at least four.</p><p>The error bounds are sharp when the rows of the interval matrix vary independently. Application to physical orbits assumes the derivative bounds throughout an extremely narrow range of mass ratios. Arbitrary readings may have no solution.</p>{link(repo+'/tree/main/supplements/eight-periods','Bounds and reproducible calculation','inline','ne')}</div></section>
<section id="inverse" class="story"><h2>Two orbits, one period</h2><div><p>Fix the inner masses at 3 and 1. Which third mass gives two motions with opposite outer winding and the same least period? For 435 inner turns and two outer turns, the crossing lies near mass 2.0031860362 and period 2757.38286. Uniqueness concerns the two selected branches within the stated rectangle.</p><pre><code>python lab.py transition 3 1 435 2 --mass 2</code></pre>
<div class="actions">{link(repo+'/releases/tag/trisolaris-1.9.0rc1','Trisolaris 1.9.0rc1')}{link(research+'trisolaris-1.9.0rc1','Source release')}{link(repo+'/blob/'+release+'/research/trisolaris-1.9.0rc1/docs/branch-bridge.md','Repeat the experiment')}</div></div></section>
{(root.parent/'strip.html').read_text().replace('</figure>',note('strip',repo+'/blob/8ecb83c2a85a42b6b589efe878299b410b9e190d/research/generator/encounters/records/S0417_8_7_1.events.json.gz')+'</figure>')}<section class="block">{section('A hundred returns',link('~/data/orbits.csv','Source data'))}
<div class="plotrow">{diagram()}<div class="prose"><h3>What the dots mean</h3><p>Each mark represents one orbit. Select an overlapping point to choose a record. The horizontal coordinate is the period multiplied by the absolute energy to the power 3/2. This quantity is invariant under Newtonian scaling.</p><p>The vertical coordinate counts alignments in a numerical sample. Some marks overlap. Their proximity alone cannot tell us whether two orbits are the same.</p></div></div>
{meters(dict(a=100,b=26,c=4948,d=2),[('a','Interval inclusions'),('b','Parent orbits'),('c','Pairs separated by time'),('d','Pairs separated by shape')])}</section>
<section class="block">{section("How a return is found")}</section>
<div class="story"><h2>01 &nbsp; Predict</h2><div><p>Use a local model near a known orbit to predict where the next return could occur. An integer pair selects the number of steps through the model and a rotation. This gives the search a starting point without scanning a whole plane.</p>
<p>For example, the pair (34, 19) gives a candidate with normalized period near 495.4394. From the generator directory, with the documented prerequisites installed, run</p>
<pre>python -m trisolaris generate 34 19 -o example.jsonl
python -m trisolaris verify example.jsonl</pre></div></div>
<div class="story"><h2>02 &nbsp; Correct</h2><div><p>The initial prediction usually misses. A Newton correction adjusts the launch to reduce the velocity error at the next stop. A separate Cartesian calculation checks the motion in ordinary coordinates.</p><p>Near a close encounter two alignments may fit inside one rounding interval of a standard numerical clock. The regularized calculation resolves the passage on a different time scale.</p></div></div>
<div class="story"><h2>03 &nbsp; Verify</h2><div><p>A tiny numerical residual is only a candidate. Enclosing the return and its derivative on a whole box gives an existence test. The supplied replay for S0068_7_3_1 repeats 8,349 interval steps. It starts from the saved centre.</p>
<pre>bash verification/arb_chain/build.sh --check
python atlas/verify.py --replay S0068_7_3_1 --workers 1</pre>
<div class="actions">{link(research+'generator/verification/arb_chain','Verifier guide')}{link('~/atlas/#S0068_7_3_1','Example record')}</div></div></div>'''
tool+=f'''<div class="story"><h2>04 &nbsp; Compare</h2><div><p>For two pairs even the interval estimates of the periods overlap. Compare shapes at both stops, accounting for relabelling, reflection and scale. The triangles carry information the clock cannot resolve.</p>
<p>Compare the two continuations from row 28. Both use the same rotation integers. The signs give two different outcomes.</p><div class="actions">{link('~/atlas/#S0028_41_30_-1','Negative sign')}{link('~/atlas/#S0028_41_30_1','Positive sign')}</div></div></div>
<section class="story"><h2>Limits</h2><div><p>All 100 listed orbits are linearly unstable. The sample is a targeted selection. It cannot estimate the frequency of stability or establish a global speed advantage over other searches.</p>
<p>Three additional close-encounter certificates have been compared with 205 reference entries. These checks establish separation within the stated comparisons. They do not establish worldwide novelty.</p><div class="actions">{link(research+'generator/encounters','Close encounters')}{link('~/three-body/','Seven questions')}</div></div></section>'''
tool+=f'''<!-- generator-evidence-7acb5dcb254bfa705c2da4e7ba9f85c8401064fb -->
<section class="story" id="generator-inputs"><h2>Where the search starts</h2><div><p>The initial velocities and the quarter-period construction come from Hristov and collaborators. Trisolaris uses selected rows of their Sofia table to predict and correct other periodic motions. The row number identifies the starting data. It does not establish a continuous family connecting the two orbits.</p><div class="actions">{link('https://github.com/xenonmsk/plato-machine/blob/7acb5dcb254bfa705c2da4e7ba9f85c8401064fb/research/generator/docs/references.md#L3-L7','Original methods and credit')}{link('https://github.com/xenonmsk/plato-machine/blob/7acb5dcb254bfa705c2da4e7ba9f85c8401064fb/research/generator/atlas/inputs.csv','Atlas inputs')}</div></div></section>
<section class="story" id="generator-shape-test"><h2>Can the two stops be exchanged?</h2><div><p>The 100 atlas entries give only 81 distinct sampled sequences of middle-body labels. Even the two pairs with overlapping period intervals have identical sampled sequences within each pair.</p><p>At each stop, divide the two shorter sides of the triangle by the longest and sort the ratios. Compare both ways of pairing the stops. In each pairing, take the largest gap between corresponding ratio intervals. Even the smaller of these two gaps exceeds 0.000648 for row 28 and 0.001636 for row 656. A zero bound would leave the comparison open.</p><div class="actions">{link('https://github.com/xenonmsk/plato-machine/blob/7acb5dcb254bfa705c2da4e7ba9f85c8401064fb/research/trisolaris/Trisolaris.tex#L262-L282','Shape test and bounds')}{link('https://github.com/xenonmsk/plato-machine/blob/7acb5dcb254bfa705c2da4e7ba9f85c8401064fb/research/trisolaris/audit.py#L24-L42','Check both pairs')}</div></div></section>
<section class="story" id="generator-paired-search"><h2>What regularization changed</h2><div><p>We ran both methods on the same starting orbits with equal CPU limits per orbit. On four held-out cases, the ordinary method found no numerical returns and the regularized method found two, with a limit of 150 seconds each. On 28 cases selected for earlier failures, the counts were zero and seven at 60 seconds each.</p><p>Only the candidate from row 417 preserved every sampled quarter sequence. It later passed interval verification. In the second group regularization also changed the initial screening. The counts show how often each method found a return within the time limit. They cannot establish a speed ratio.</p><div class="actions">{link('https://github.com/xenonmsk/plato-machine/blob/7acb5dcb254bfa705c2da4e7ba9f85c8401064fb/research/generator/encounters/README.md#L46-L57','Selection and CPU times')}{link('https://github.com/xenonmsk/plato-machine/blob/7acb5dcb254bfa705c2da4e7ba9f85c8401064fb/research/generator/encounters/benchmark.csv','Paired observations')}</div></div></section>
<section class="story" id="generator-replay"><h2>What can be checked offline?</h2><div><p>From the generator directory, these two commands check stored data and recount the paired experiment. They use the Python standard library. They neither integrate the trajectories again nor repeat the timing measurements.</p><p>For the paper, we repeated the physical-time integration for S0068_7_3_1 with the same verifier and recovered the same certificate. We did not repeat the other 102 integrations. Of the 205 comparison records, 105 outside the atlas supplied interval bounds that we took as inputs.</p><pre>python3 -IB ../trisolaris/audit.py .
python3 -IB encounters/count.py</pre><div class="actions">{link('https://github.com/xenonmsk/plato-machine/blob/7acb5dcb254bfa705c2da4e7ba9f85c8401064fb/research/trisolaris/README.md#L15-L31','Reproduction record')}{link('https://github.com/xenonmsk/plato-machine/blob/7acb5dcb254bfa705c2da4e7ba9f85c8401064fb/research/trisolaris/Trisolaris.tex#L284-L298','Reference intervals')}</div></div></section>
'''
tool+=section('Research paper')+paper(next(i for i,x in enumerate(papers) if x[0]=='trisolaris/Trisolaris'))
tool+=f'''<section class="story" id="generator-release"><h2>Theory-guided generation</h2><div><h3>Trisolaris 1.9.0rc3</h3><p>A new versioned research snapshot links the previous source release to exact physical return data, new verification programs and a continuation guide. The old atlas and its original counts remain unchanged. Candidate trajectories are kept distinct from certified complete motions.</p><div class="actions">{link(repo+'/tree/76c6d62a2f1efe95f89e7888377209b4506dc6a5/research/trisolaris-1.9.0rc3','Source and continuation guide')}{link('~/three-body/#minimum-thickness','Read the theorem and assumptions')}</div></div></section>'''
page('generator/','Orbit generator',tool)
page('tools/','Scientific tools',lead('Scientific tools','Explore the <em>data.</em>','Use the same data to watch a motion, run a search or check a certificate.')+f"""<div class="story"><h2>Orbit atlas</h2><div><p>Follow three masses together or compare the 100 records by period. Move the clock back and forth to see the two stops.</p>{link('~/atlas/','Launch viewer','action')}</div></div>
<div class="story"><h2>Trisolaris</h2><div><p>Generate a numerical return from an integer pair, then check the interval bounds and test equivalence under symmetries.</p>{link('~/generator/','Explore the generator','action')}</div></div>
<div class="story"><h2>Formal proofs</h2><div><p>Inspect the Lean statements and replay the period and similarity lemmas with the specified toolchain.</p>{link(research+'q1/brake-key','Open Lean files')}</div></div>""")

# Rebuild every static page and seal only public browser assets.
import hashlib,subprocess,sys
subprocess.run([sys.executable,'-IB',root/'data/validate_public.py',root/'data/public.json'],check=True)
import runpy
strings=runpy.run_path(str(root.parent/'translate.py'))
strings['mirror'](root)
resources=runpy.run_path(str(root.parent/'fingerprint.py'))['assets'](root,rev)
manifest={'schema':1,'files':{}}
for path in sorted(root.rglob('*')):
    if path.is_symlink():raise ValueError(path)
    if not path.is_file() or path.name=='MANIFEST.json' or 'replay' in path.parts:continue
    name=path.relative_to(root).as_posix()
    if path.suffix not in {'.html','.css','.js','.json','.svg','.woff2','.txt','.png','.csv','.xml','.ico'} and name!='.nojekyll':continue
    # Original replay files stay in Git. Transfer the browser copy only.
    if name in resources or name=='assets/cinema.js':continue
    manifest['files'][name]=hashlib.sha256(path.read_bytes()).hexdigest()
(root/'MANIFEST.json').write_text(json.dumps(manifest,indent=2,sort_keys=True)+'\n')
print(len(manifest['files']),'web files ready')
