"""Convert a moonshot NOTE.md (RNAAS draft) into an AASTeX v7 manuscript.
usage: python md2aastex.py NOTE.md out.tex [--figure file.png] [--class aastex7|aastex631]
Handles both draft layouts: '**Title:** / **Abstract (...):**' lines or '# Title' + '## Abstract'.
Author, affiliation and e-mail are placeholders for Julian to fill in."""
import re, sys

SUP = dict(zip('⁰¹²³⁴⁵⁶⁷⁸⁹⁻', '0123456789-')); SUB = dict(zip('₀₁₂₃₄₅₆₇₈₉', '0123456789'))
UNI = {'±': r'$\pm$', 'µ': r'$\mu$', 'ň': r'\v{n}', 'š': r'\v{s}', 'Š': r'\v{S}', 'Δ': r'$\Delta$', 'Ω': r'$\Omega$', 'γ': r'$\gamma$',
       'π': r'$\pi$', 'σ': r'$\sigma$', 'χ': r'$\chi$', 'ω': r'$\omega$', 'φ': r'$\phi$', 'Σ': r'$\Sigma$', '–': '--', '—': '---',
       '→': r'$\rightarrow$', '−': r'$-$', '≈': r'$\approx$', '≤': r'$\leq$', '≥': r'$\geq$', '≳': r'$\gtrsim$', '≲': r'$\lesssim$',
       '⋆': r'$_\star$', '☉': r'$_\odot$', '⊙': r'$_\odot$', '·': r'$\cdot$', '×': r'$\times$', '″': r"$''$", '∈': r'$\in$', '√': r'$\surd$',
       '⊕': r'$_\oplus$', '°': r'$^\circ$', '<': r'$<$', '>': r'$>$', '…': r'\ldots{}', '’': "'", '“': '``', '”': "''"}

def inline(t):
    keep = []
    def stash(s): keep.append(s); return f'\x00{len(keep) - 1}\x00'
    t = re.sub(r'`([^`]+)`', lambda m: stash(r'\texttt{' + m.group(1).replace('\\', r'\textbackslash{}').replace('_', r'\_').replace('%', r'\%').replace('&', r'\&').replace('#', r'\#') + '}'), t)
    t = re.sub(r'https?://[^\s)]+[^\s).,;]', lambda m: stash(r'\url{' + m.group(0) + '}'), t)
    t = re.sub(r'\b([A-Za-z])_[☉⊙]', lambda m: stash('$' + m.group(1) + r'_\odot$'), t)
    t = re.sub(r'\^\{([^}]*)\}', lambda m: stash('$^{' + m.group(1) + '}$'), t)
    t = t.replace('\\', r'\textbackslash{}')
    for a, b in [('%', r'\%'), ('&', r'\&'), ('#', r'\#'), ('~', r'\textasciitilde{}')]: t = t.replace(a, b)
    t = re.sub(r'\b([A-Za-zχ])(²?)_([A-Za-z0-9]+)', lambda m: stash('$' + {'χ': r'\chi '}.get(m.group(1), m.group(1)) + ('^2' if m.group(2) else '') + '_{' + (r'\rm ' if len(m.group(3)) > 1 else '') + m.group(3) + '}$'), t)
    t = t.replace('_', r'\_')
    t = re.sub('[' + ''.join(SUP) + ']+', lambda m: '$^{' + ''.join(SUP[c] for c in m.group(0)) + '}$', t)
    t = re.sub('[' + ''.join(SUB) + ']+', lambda m: '$_{' + ''.join(SUB[c] for c in m.group(0)) + '}$', t)
    t = ''.join(UNI.get(c, c) for c in t)
    t = re.sub(r'\*\*(.+?)\*\*', r'\\textbf{\1}', t); t = re.sub(r'(?<![\w*])\*(?!\s)(.+?)(?<!\s)\*(?![\w*])', r'\\textit{\1}', t)
    t = re.sub('\x00(\\d+)\x00', lambda m: keep[int(m.group(1))], t)
    t = re.sub('\x00(\\d+)\x00', lambda m: keep[int(m.group(1))], t)
    while '$$' in t: t = t.replace('$$', ' ')
    return t

def convert(md, fig=None, cls='aastex701'):
    L = md.splitlines(); title = abstract = None; body, refs, figcap, table = [], [], None, []
    i = 0; section = None
    while i < len(L):
        l = L[i]
        if l.startswith('# '):
            if 'DRAFT' not in l: title = l[2:].strip()
        elif l.startswith('**Title:**'): title = l.split('**Title:**', 1)[1].strip()
        elif l.startswith('**Author:**') or re.match(r'^\*Draft .*\*$', l.strip()): pass
        elif l.startswith('**Abstract'): abstract = l.split(':**', 1)[1].strip()
        elif l.startswith('**References:**'): refs += [r.strip() for r in l.split(':**', 1)[1].split(';') if r.strip()]
        elif l.startswith('**Figure 1.**'): figcap = l.split('**Figure 1.**', 1)[1].strip()
        elif l.startswith('## '):
            section = l[3:].strip()
            if section.lower() not in ('abstract', 'references'): body.append(r'\section{' + inline(section) + '}')
        elif l.startswith('### '): body.append(r'\subsection{' + inline(l[4:].strip()) + '}')
        elif l.startswith('|'):
            table.append([c.strip() for c in l.strip().strip('|').split('|')])
            if not (i + 1 < len(L) and L[i + 1].startswith('|')): body.append('%TABLE%')
        elif section and section.lower() == 'abstract' and l.strip():
            abstract = (abstract + ' ' if abstract else '') + l.strip()
        elif section and section.lower() == 'references' and l.strip().startswith('- '): refs.append(l.strip()[2:])
        elif re.match(r'^(\s*)- ', l):
            items = []
            while i < len(L) and (re.match(r'^\s*- ', L[i]) or (L[i].startswith('  ') and L[i].strip() and items)):
                m = re.match(r'^(\s*)- (.*)', L[i])
                if m: items.append([len(m.group(1)) // 2, m.group(2)])
                else: items[-1][1] += ' ' + L[i].strip()
                i += 1
            out, depth = [], -1
            for lev, txt in items:                       # top level -> paragraphs with run-in heads; nested -> itemize
                while depth < lev:
                    if depth >= 0: out.append(r'\begin{itemize}')
                    depth += 1
                while depth > lev:
                    depth -= 1
                    if depth >= 0: out.append(r'\end{itemize}')
                out.append(('' if lev == 0 else r'\item ') + inline(txt) + ('\n' if lev == 0 else ''))
            while depth > 0: out.append(r'\end{itemize}'); depth -= 1
            body += out; continue
        elif l.strip():
            para = [l.strip()]
            while i + 1 < len(L) and L[i + 1].strip() and not re.match(r'^(#|\||\s*- |\*\*(Title|Author|Abstract|References|Figure)\b)', L[i + 1]):
                i += 1; para.append(L[i].strip())
            body.append(inline(' '.join(para)) + '\n')
        i += 1
    if table:
        hdr, rows = table[0], [r for r in table[1:] if not set(''.join(r)) <= set('-: ')]
        n = len(hdr); wide = n > 4
        tab = [r'\begin{table*}' if wide else r'\begin{table}', r'\centering', r'\tiny' if wide else r'\footnotesize',
               (r'\resizebox{\textwidth}{!}{' if wide else '') + r'\begin{tabular}{' + 'l' * n + '}', r'\hline', ' & '.join(inline(h) for h in hdr) + r' \\', r'\hline']
        tab += [' & '.join(inline(c) for c in r) + r' \\' for r in rows] + [r'\hline', r'\end{tabular}' + ('}' if wide else ''), r'\end{table*}' if wide else r'\end{table}']
        body = [('\n'.join(tab) if b == '%TABLE%' else b) for b in body]
    pre = [r'\documentclass{' + cls + '}', r'% RNAAS: <= 1,500 words incl. title, headers, captions, references; abstract <= 150 words;',
           r'% one figure OR one table; single-author notes use "I". Submit at https://aas.msubmit.net (no fee).', '',
           r'\begin{document}', r'\title{' + inline(title or 'TITLE') + '}', '',
           r'\author{Julian [Surname]}', r'\affiliation{[Affiliation, or Independent Researcher, City, Country]}', r'\email{[your e-mail]}', '',
           r'\begin{abstract}', inline(abstract or ''), r'\end{abstract}', '', r'\keywords{[UAT concepts are chosen during submission]}', '']
    post = []
    if figcap and fig:
        post = [r'\begin{figure}', r'\centering', r'\includegraphics[width=\linewidth]{' + fig + '}', r'\caption{' + inline(figcap) + '}', r'\end{figure}', '']
    def label(r):
        y = re.search(r'(19|20)\d\d', r); y = y.group(0) if y else ''
        head = r[:y and r.find(y)] if y else r
        sur = re.split(r',| et al| \(|\s(?=\d)', head.strip())[0].strip() or 'Anon'
        many = ('et al' in head) or ('&' in head) or head.count(',') > 2
        return inline(sur) + (' et al.' if many else '') + '(' + y + ')'
    bib = [r'\begin{thebibliography}{}'] + [r'\bibitem[' + label(r) + ']{r' + str(k) + '} ' + inline(r) for k, r in enumerate(refs)] + [r'\end{thebibliography}', '', r'\end{document}']
    return '\n'.join(pre + body + post + bib) + '\n'

if __name__ == '__main__':
    a = sys.argv; fig = a[a.index('--figure') + 1] if '--figure' in a else None; cls = a[a.index("--class") + 1] if "--class" in a else "aastex701"
    open(a[2], 'w', encoding='utf-8').write(convert(open(a[1], encoding='utf-8').read(), fig, cls))
