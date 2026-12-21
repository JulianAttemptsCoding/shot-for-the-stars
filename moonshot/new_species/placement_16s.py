"""Protologue QA for the two jellyfish Nitrosopumilus: (1) placement in the GTDB R232 archaeal tree (sister lineages,
nearest named species by patristic distance); (2) 16S rRNA identity to every named Nitrosopumilaceae species rep."""
import gzip, io, re, zipfile, pandas as pd, parasail
from Bio import Phylo
D = '../../.moonshot-local/dl_genomes'
T = Phylo.read(io.StringIO(gzip.open('../../.moonshot-local/ar53.tree.gz', 'rt').read()), 'newick')
reps = pd.read_csv('../../.moonshot-local/nitrosopumilaceae_reps.csv'); sp = dict(zip(reps.accession, reps.sp.str.replace('s__', '')))
named = {a for a, s in sp.items() if not re.search(r' sp\d+$', s)}
leaf = {c.name: c for c in T.get_terminals()}
J = {'RS_GCF_965262695.1': 'N. cotylorhizae (draft)', 'RS_GCF_965263415.1': 'N. medusicola (draft)'}
for a, lab in J.items():
    path = T.get_path(leaf[a]); out = []
    for anc in reversed(path[:-1]):
        tips = [t.name for t in anc.get_terminals()]
        if len(tips) > 1:
            out.append((len(tips), anc.confidence if anc.confidence is not None else anc.name, [sp.get(t, t) for t in tips if t != a][:6]))
        if len(out) == 3: break
    d = sorted((T.distance(leaf[a], leaf[n]), sp[n]) for n in named if n in leaf)[:3]
    print(f'{lab}: sister clades (size, support, members) ->'); [print('   ', o) for o in out]
    print('   nearest named by patristic distance:', [(s, round(x, 3)) for x, s in d])
def fasta(fn):
    z = zipfile.ZipFile(fn); f = [n for n in z.namelist() if n.endswith('.fna')][0]; seqs, cur, name = {}, [], None
    for l in z.read(f).decode().splitlines():
        if l.startswith('>'):
            if name: seqs[name] = ''.join(cur)
            name, cur = l[1:].split()[0], []
        else: cur.append(l.strip().upper())
    seqs[name] = ''.join(cur); return seqs
def s16(acc):
    z = zipfile.ZipFile(f'{D}/{acc}.zip'); g = [n for n in z.namelist() if n.endswith('.gff')][0]
    for l in z.read(g).decode().splitlines():
        f = l.split('\t')
        if len(f) > 8 and f[2] == 'rRNA' and '16S' in f[8]:
            s = fasta(f'{D}/{acc}.fna.zip')[f[0]][int(f[3]) - 1:int(f[4])]
            return s if f[6] == '+' else s[::-1].translate(str.maketrans('ACGT', 'TGCA'))
rc = lambda s: s[::-1].translate(str.maketrans('ACGTN', 'TGCAN'))
def best_hit(q, genome):
    k = 16; qk = {q[i:i + k] for i in range(len(q) - k)}; best = (0, None)
    for name, s in genome.items():
        for strand, ss in (('+', s), ('-', rc(s))):
            hits = [i for i in range(0, len(ss) - k, 8) if ss[i:i + k] in qk]
            if len(hits) > best[0]:
                c = sorted(hits)[len(hits) // 2]; best = (len(hits), ss[max(0, c - 2500):c + 2500])
    if not best[1]: return None
    r = parasail.sg_trace_scan_16(q, best[1], 10, 1, parasail.dnafull); tb = r.traceback
    cols = [(x, y) for x, y in zip(tb.query, tb.ref)]
    while cols and cols[0][0] == '-': cols.pop(0)
    while cols and cols[-1][0] == '-': cols.pop()
    m = sum(x == y and x != '-' for x, y in cols); return 100 * m / len(cols), len(cols)
q = {lab: s16(a[3:]) for a, lab in J.items()}
print({k: len(v) for k, v in q.items()})
rows = []
for a in sorted(named):
    g = fasta(f'{D}/{a[3:]}.fna.zip')
    rows.append(dict(named=sp[a], **{lab: (lambda h: round(h[0], 2) if h else None)(best_hit(s, g)) for lab, s in q.items()}))
x = best_hit(q['N. cotylorhizae (draft)'], {'q': q['N. medusicola (draft)']})
o = pd.DataFrame(rows).sort_values('N. cotylorhizae (draft)', ascending=False); o.to_csv('data/jellyfish_16s.csv', index=False)
print(o.head(8).to_string(index=False)); print('16S cotylorhizae vs medusicola:', round(x[0], 2), 'over', x[1], 'cols')
