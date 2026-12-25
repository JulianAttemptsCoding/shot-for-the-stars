"""Convert a NOTE.md into a manuscript in the style of CAOSP (Contrib. Astron. Obs. Skalnate Pleso, class caosp310 from https://www.astro.sk/caosp/).
usage: python md2caosp.py paper1|paper2|paper3 REFS.json OUTDIR [--email ADDRESS]
Writes OUTDIR/<name>.tex and .bib. REFS.json holds the looked-up data of every reference (Crossref, arXiv, Zenodo)."""
import json, os, re, sys, html
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); from md2aastex import inline
M = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
P = dict(paper1=dict(d='kepler1541', name='juan_white_dwarfs', fig='kepler1541.pdf', title='White dwarfs occulted by their stars in Kepler-1541, CTOI~290048573 and TIC~238067278', h='White dwarfs occulted by their stars',
             kw='white dwarfs -- binaries: eclipsing -- techniques: radial velocities -- stars: individual: Kepler-1541, CTOI 290048573, TIC 238067278'),
         paper2=dict(d='longp_eb', name='juan_low_mass_stars', fig='longp_eb.pdf', title='Masses and radii of eight low-mass stars eclipsing Sun-like stars on 30--70 day orbits, from Gaia DR4 and TESS', h='Eight low-mass stars eclipsing Sun-like stars',
             kw='binaries: eclipsing -- binaries: spectroscopic -- stars: low-mass -- stars: fundamental parameters'),
         paper3=dict(d='rv_first', name='juan_gaia_orbits', fig=None, title='Most Gaia DR4 spectroscopic orbits of FGK dwarfs with periods below 2 days and brown-dwarf minimum masses are not real', h='False short-period orbits in Gaia DR4',
             kw='binaries: spectroscopic -- brown dwarfs -- techniques: radial velocities -- techniques: photometric -- catalogs'))
ACC = {'é': r"{\'e}", 'É': r"{\'E}", 'è': r'{\`e}', 'ö': r'{\"o}', 'ü': r'{\"u}', 'ä': r'{\"a}', 'á': r"{\'a}", 'í': r"{\'i}", 'ó': r"{\'o}", 'ñ': r'{\~n}', 'ç': r'{\c{c}}', 'ø': r'{\o}', 'š': r'{\v{s}}', 'č': r'{\v{c}}', 'ř': r'{\v{r}}', 'ž': r'{\v{z}}', 'ã': r'{\~a}', 'ô': r'{\^o}', 'ł': r'{\l}', '–': '--', '’': "'", '&': r'\&', 'ú': r"{\'u}", 'ë': r'{\"e}', 'ý': r"{\'y}", 'ń': r"{\'n}", 'ê': r'{\^e}', 'ï': r'{\"i}', 'î': r'{\^i}', 'à': r'{\`a}', 'ò': r'{\`o}', 'å': r'{\aa}', '\u2010': '-', '\u2011': '-', '\xa0': '~', '_': r'\_', '%': r'\%', '⊙': r'$_\odot$'}
asc = lambda t: ''.join(ACC.get(c, c) for c in t)
JN = {'ApJ': r'\apj', 'AJ': r'\aj', 'A&A': r'\aap', 'MNRAS': r'\mnras', 'PASP': r'\pasp', 'RNAAS': 'Research Notes of the AAS'}
FIX = {'10.3847/0004-637X/822/2/86': 'False Positive Probabilities for All Kepler Objects of Interest: 1284 Newly Validated Planets and 428 Likely False Positives',
       '10.1088/0004-637X/767/2/111': 'Characterizing the Cool KOIs. V. KOI-256: A Mutually Eclipsing Post-common Envelope Binary'}
WEB = {'548058859427458688': ('Gaia DR4 + TESS eclipsing white dwarf binary, P = 19.542 d', 0), 'ellipsoidal': ('Gaia DR4 + TESS census of non-eclipsing ellipsoidal compact binaries', 0)}

def bib(refs, all_):
    out, keys = [], []
    for r in refs:
        o = next(x for x in all_ if x['ref'] == r); y = re.search(r'(?<!\d)((?:19|20)\d\d)([a-z]?)(?=[,.])', r); lab = r[:y.start()].strip().rstrip(',')
        many = 'et al' in lab; sur = re.split(r',| et al', lab)[0]; two = re.search(r'^(.*?), .*?& ([^,]+),', lab)
        if lab.startswith('MV2'): sur = lab; text = 'MV2'
        elif two and not many: text = f'{two[1]} & {two[2]}'
        elif lab == 'Gaia Collaboration': text = lab
        else: text = sur + (' et al.' if many else '')
        key = re.sub(r'\W', '', re.sub(r'\W.*', '', sur if not sur.startswith('Gaia') else 'GaiaCollab').encode('ascii', 'ignore').decode()) + y[1] + y[2]; keys.append((text, y[1] + y[2], key))
        kind = o.get('kind'); A = o.get('authors') or [lab]
        if sur.startswith('Gaia'): au = '{Gaia Collaboration}'
        elif lab.startswith('MV2'): au = '{MV2 of Munim, Inc.}'
        else:
            A = [a if ',' in a else (a.split()[-1] + ', ' + ' '.join(a.split()[:-1])) for a in A]
            au = ' and '.join('{' + asc(a.split(',')[0].strip()) + '},' + asc(a.split(',', 1)[1]) for a in A[:8]) + (' and others' if len(A) > 8 else '')
        ti = {k.lower(): v for k, v in FIX.items()}.get((o.get('doi') or '').lower(), re.sub(r'\s+', ' ', re.sub(r'<[^>]+>', '', html.unescape(o.get('title', ''))))).replace(' : ', ': ')
        f = dict(author=au, title='{' + asc(ti) + '}', year=y[1])
        if kind == 'journal': t = 'ARTICLE'; f.update(journal=JN[o['journal']], volume=o['volume'], pages=o['page'], doi=o['doi'])
        elif kind == 'arxiv': t = 'ARTICLE'; f.update(journal='arXiv e-prints', eprint=o['eprint'])
        elif kind == 'zenodo': t = 'MISC'; f.update(howpublished=r'Zenodo, \href{https://doi.org/' + o['doi'] + '}{DOI: ' + o['doi'] + '}')
        else:
            u = re.search(r'https?://\S+', r)[0]; t = 'MISC'; f.update(title='{' + next(v[0] for k, v in WEB.items() if k in u) + '}', howpublished=r'\url{' + u + '}')
        out.append('@' + t + '{' + key + ',\n' + ',\n'.join(f'  {k} = {{{v}}}' if k not in ('journal',) or not v.startswith('\\') else f'  {k} = {{{v}}}' for k, v in f.items()) + '\n}\n')
    return '\n'.join(out), keys

def main():
    c = P[sys.argv[1]]; all_ = json.load(open(sys.argv[2])); O = sys.argv[3]; os.makedirs(O, exist_ok=True); mail = sys.argv[sys.argv.index('--email') + 1] if '--email' in sys.argv else None
    md = open(f'{M}/{c["d"]}/NOTE.md', encoding='utf-8').read(); md, rf = md.split('## References'); refs = [l[2:].strip() for l in rf.splitlines() if l.startswith('- ')]
    b, keys = bib(refs, all_); used = set(); T = []
    def tok(s): T.append(s); return f'\x01{len(T) - 1}\x01'
    def cite(t):
        t = t.replace('MV2 of Munim, Inc. (', 'MV2 (')
        for text, y, k in sorted(keys, key=lambda q: -len(q[0])):
            a = re.escape(text).replace(r'\ ', r'\s')
            def r(m, k=k, f=None): used.add(k); return tok(f)
            t = re.sub(a + r"’s \(" + y + r'\)|' + a + r"'s \(" + y + r'\)', lambda m: r(m, f=r"\citeauthor{%s}'s \citeyearpar{%s}" % (k, k)), t)
            t = re.sub(a + r' \(' + y + r'\)', lambda m: r(m, f=r'\citet{%s}' % k), t)
            t = re.sub(a + r' \(' + y + r', Sect\. ([\d.]+)\)', lambda m: r(m, f=r'\citet[Sect.~%s]{%s}' % (m[1], k)), t)
            t = re.sub(a + r' \(' + y + r'; ', lambda m: r(m, f=r'\citeauthor{%s}' % k) + ' (' + tok(r'\citeyear{%s}' % k) + '; ', t)
            for y2, k2 in [(q[1], q[2]) for q in keys if q[0] == text and q[2] != k]:
                t = re.sub(a + ' ' + y + ', ' + y2 + r'(?!\d)', lambda m: (used.add(k2), r(m, f=r'\citealt{%s,%s}' % (k, k2)))[1], t)
            t = re.sub(a + ' ' + y + r'(?![\da-z])', lambda m: r(m, f=r'\citealt{%s}' % k), t)
        return t
    def fmt(t):
        t = cite(t)
        t = re.sub(r'doi:(10\.\d+)/(zenodo\.\d+)', lambda m: tok(r'\href{https://doi.org/%s/%s}{doi:\allowbreak{}%s/\allowbreak{}%s}' % (m[1], m[2], m[1], m[2])), t)
        t = re.sub(r'km/s', lambda m: tok(r'km\,s$^{-1}$'), t)
        t = re.sub(r'(?<=[\d)]) (?=(\x01\d+\x01|d|h|K|pc|ppm|kpc|Gyr|M☉|R☉|M_J|R_J|mag|cycles)(?![\w]))', lambda m: tok(r'\,'), t) if True else t
        t = re.sub(r'\b(TIC|CTOI|Gaia DR4|Fig\.|Tab\.) (?!\d{15})(?=[\d]|\x01)', lambda m: m[1] + tok('~'), t)
        t = t.replace('Fig. 1', tok(r'Fig.~\ref{f1}')); t = re.sub(r'Tab\.\x01\d+\x01(\d)', lambda m: tok(r'Tab.~\ref{t%s}' % m[1]), t); t = re.sub(r'Fig\.\x01\d+\x01(\d)', lambda m: tok(r'Fig.~\ref{f%s}' % m[1]), t)
        t = re.sub(r'\bM([12])\b|\bM([₁₂])', lambda m: tok(r'$M_%s$' % (m[1] or '₀₁₂'.index(m[2]))), t); t = re.sub(r'\b([RK])([₁₂])', lambda m: tok('$%s_%s$' % (m[1], '₀₁₂'.index(m[2]))), t); t = re.sub(r'([TN])([₀₁₂])', lambda m: tok('$%s_%s$' % (m[1], '₀₁₂'.index(m[2]))), t)
        t = re.sub(r'(?<![\w*])P(?= = |<| <| \(d\)|\.$|\.\s)', lambda m: tok('$P$'), t); t = re.sub(r'\bn = N − 6 for N = ', lambda m: tok('$n=N-6$ for $N=$~'), t); t = re.sub(r'x = 2/\(9n\) and F ', lambda m: tok('$x=2/(9n)$ and $F$ '), t)
        t = re.sub(r'\(F x\^\{1/2\} \+ 1 − x\)\^\{3\}', lambda m: tok(r'$(F\sqrt{x}+1-x)^3$'), t)
        t = re.sub(r'"([^"]+)"', lambda m: tok('``') + m[1] + tok("''"), t)
        t = re.sub(r'(?<![\w*])P(?= and )', lambda m: tok('$P$'), t); t = re.sub(r'(?<![\w*])([GR])(?= [<=] )', lambda m: tok('$%s$' % m[1]), t); t = t.replace('R⋆/a', tok(r'$R_\star/a$')).replace('ln L', tok(r'$\ln L$')).replace('E(B−V)', tok('$E(B-V)$')).replace('BP−RP', tok(r'$G_{\rm BP}-G_{\rm RP}$')); t = re.sub(r'^e(?=$| \()', lambda m: tok('$e$'), t)
        t = inline(t)
        while '\x01' in t: t = re.sub('\x01(\\d+)\x01', lambda m: T[int(m[1])], t)
        return t.replace("''", "''").replace('$$', '')
    L = md.splitlines(); body = []; ab = []; sec = None; i = 0; tab = 0; cap = None; figcap = None; ack = None; pend = None
    while i < len(L):
        l = L[i].strip()
        if not l or l.startswith('# ') or l.startswith('**Title:**') or l.startswith('**Author:**') or re.match(r'^\*Draft', l): pass
        elif l.startswith('**Abstract:**'): ab.append(l.split(':**', 1)[1].strip())
        elif l.startswith('**Figure 1.**'): figcap = fmt(l.split('**Figure 1.**', 1)[1].strip())
        elif l.startswith('**Acknowledgements:**'): ack = fmt(l.split(':**', 1)[1].strip())
        elif m := re.match(r'^\*\*Table (\d)\.\*\* (.*)', l): cap = fmt(m[2])
        elif l.startswith('### '): body.append(r'\subsection{' + fmt(l[4:]) + '}')
        elif l.startswith('## '):
            sec = l[3:]
            if sec != 'Abstract': body.append(r'\section{' + fmt(sec) + '}')
        elif sec == 'Abstract': ab.append(l)
        elif l.startswith('|'):
            rows = []
            while i < len(L) and L[i].startswith('|'): rows.append([x.strip() for x in L[i].strip().strip('|').split('|')]); i += 1
            i -= 1; rows = [r for r in rows if not set(''.join(r)) <= set('-: ')]; n = len(rows[0]); tab += 1; assert cap, 'table without caption'
            wide = max(len(x) for q in rows for x in q[1:]) > 18; small = r'\scriptsize' if n == 9 or wide and n == 4 else r'\footnotesize'; sep = 1.8 if n == 9 else 1.8 if wide else 4
            body.append('\\begin{table}[t]\n' + small + '\n\\setlength{\\tabcolsep}{' + str(sep) + 'pt}\n\\begin{center}\n\\caption{' + cap + '}\n\\label{t' + str(tab) + '}\n\\begin{tabular}{' + 'l' * n + '}\n\\hline\\hline\n' + ' & '.join(fmt(x) for x in rows[0]) + ' \\\\\n\\hline\n' + '\n'.join(' & '.join(fmt(x) for x in r) + r' \\' for r in rows[1:]) + '\n\\hline\\hline\n\\end{tabular}\n\\end{center}\n\\end{table}\n'); cap = None
        elif l.startswith('- '):
            it = []
            while i < len(L) and L[i].startswith('- '): it.append(r'\item ' + fmt(L[i][2:].strip())); i += 1
            i -= 1; body.append('\\begin{itemize}\n' + '\n'.join(it) + '\n\\end{itemize}\n')
        else: body.append(fmt(l) + '\n')
        i += 1
    if c['fig']:
        f = '\\begin{figure}[!tp]\n\\centerline{\\includegraphics[width=11.5cm,clip=]{' + c['fig'] + '}}\n\\caption{' + figcap + '}\n\\label{f1}\n\\end{figure}\n'; k = next(j for j, x in enumerate(body) if r'\ref{f1}' in x); body.insert(k + 1, f)
    tex = '\n'.join([r'\documentclass{caosp310}', r'\usepackage{graphicx}', r'\usepackage{textcomp}', r'\usepackage{natbib}', r'\bibliographystyle{caosp310}', r'\providecommand{\eprint}[1]{\href{https://arxiv.org/abs/#1}{arXiv:#1}}', r'\emergencystretch=3em', r'\begin{document}', r'\htitle{' + c['h'] + '}', r'\hauthor{J.\,Juan}', r'\title{' + c['title'] + '}', r'\author{Julian\,Juan}',
        r'\institute{Independent researcher' + (r', \email{' + mail + '}' if mail else '') + '}', r'\maketitle', r'\begin{abstract}', fmt(' '.join(ab)), r'\keywords{' + c['kw'] + '}', r'\end{abstract}', ''] + body + ([r'\acknowledgements', ack] if ack else []) + ['', r'\bibliography{' + c['name'] + '}', r'\end{document}', ''])
    open(f'{O}/{c["name"]}.tex', 'w', encoding='utf-8', newline='\n').write(tex); open(f'{O}/{c["name"]}.bib', 'w', encoding='utf-8', newline='\n').write(b)
    miss = [k for *_, k in keys if k not in used]; print(sys.argv[1], 'references', len(keys), 'not cited in the text:', miss, '| non-ASCII left:', sorted({ch for ch in tex + b if ord(ch) > 127}))
main()
