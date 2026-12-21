"""Independent species check: skani ANI of each Sanger Nitrosopumilaceae candidate vs all 30 named Nitrosopumilaceae
species representatives (GTDB R232) and vs each other. Species boundary: ANI < 95%."""
import pandas as pd, requests, zipfile, io, os, time, itertools, pyskani
D = '../../.moonshot-local/dl_genomes'; os.makedirs(D, exist_ok=True)
reps = pd.read_csv('../../.moonshot-local/nitrosopumilaceae_reps.csv'); named = reps[~reps.sp.str.contains(r' sp\d+$')]
cand = pd.read_csv('data/sanger_candidates_hosts.csv'); cand = cand[cand.family == 'f__Nitrosopumilaceae']
def seqs(acc):
    a = acc[3:]; fn = f'{D}/{a}.fna.zip'
    if not os.path.exists(fn):
        r = requests.get(f'https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{a}/download', params={'include_annotation_type': 'GENOME_FASTA'}, timeout=300)
        open(fn, 'wb').write(r.content); time.sleep(0.5)
    z = zipfile.ZipFile(fn); fna = [n for n in z.namelist() if n.endswith('.fna')][0]
    out, cur = [], []
    for line in z.read(fna).decode().splitlines():
        if line.startswith('>'):
            if cur: out.append(''.join(cur).encode())
            cur = []
        else: cur.append(line.strip())
    if cur: out.append(''.join(cur).encode())
    return out
db = pyskani.Database()
for r in named.itertuples(): db.sketch(r.sp.replace('s__', ''), *seqs(r.accession))
for r in cand.itertuples(): db.sketch(r.species.replace('s__', '') + ' [cand]', *seqs(r.accession))
rows = []
for r in cand.itertuples():
    hits = db.query(r.species, *seqs(r.accession))
    hits = [h for h in hits if h.reference_name != r.species.replace('s__', '') + ' [cand]']
    best = max(hits, key=lambda h: h.identity) if hits else None
    bn = max([h for h in hits if '[cand]' not in h.reference_name], key=lambda h: h.identity, default=None)
    rows.append(dict(species=r.species, host=r.host, top_hit=best.reference_name if best else 'none (<~80%)', top_ani=round(best.identity * 100, 2) if best else None,
                     top_af=round(best.query_fraction * 100, 1) if best else None, closest_named=bn.reference_name if bn else 'none (<~80%)', named_ani=round(bn.identity * 100, 2) if bn else None))
o = pd.DataFrame(rows); o.to_csv('data/ani_check.csv', index=False)
pd.set_option('display.width', 220); print(o.to_string(index=False))
print('max ANI to any other genome:', o.top_ani.max(), '| any >= 95:', (o.top_ani >= 95).any())
