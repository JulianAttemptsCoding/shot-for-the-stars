"""Third batch: refine what the long search found, then check it against fresh tables and against the 278 packings already sent.
usage: finish.py refine [kind:N[,N..] ...]   needs no network, resumable, writes pack3/trial (default: every entry)
       finish.py check                       rereads the live tables, writes pck/, records.csv and pack3/batch3.zip; sends nothing"""
import csv, sys, zipfile
from search import HERE, S, KINDS, batch, refresh
import boxes, refine, check50
GAIN = check50.D('1e-7'); NAME = 'Julian'; work = S/'trial'; work.mkdir(exist_ok=True); out = HERE/'pck'
sent = {p.stem: p for d in ('pck', 'batch2/pck') for p in (HERE.parent/d).glob('*.pck')}
radius = lambda p: check50.D(p.read_text().split(None, 1)[0])
if sys.argv[1] == 'refine':
    sys.argv = ['refine.py', '--min-gain', '1e-7', '--out', str(work)]+(sys.argv[2:] or ['all']); refine.main()
elif sys.argv[1] == 'check':
    refresh(); out.mkdir(exist_ok=True); rows = []; bad = []
    for old in out.glob('*.pck'): old.unlink()
    for p in sorted(work.glob('*.pck')):
        k, n, r, ok, *_ = check50.check(p)
        if not ok: bad.append(p.name); continue
        listed = check50.D(boxes.table(k)[n]); before = radius(sent[p.stem]) if p.stem in sent else None
        if r/listed-1 <= GAIN or (before and r/before-1 <= GAIN): continue
        t = p.read_text().splitlines(); t[1] = NAME; (out/p.name).write_text('\n'.join(t)+'\n')
        rows.append([k, n, listed, r, f'{float(r/listed-1):.4e}', 'better than sent' if before else 'new', f'{float(r/before-1):.4e}' if before else ''])
    with (HERE/'records.csv').open('w', newline='') as f:
        w = csv.writer(f); w.writerow('container N listed_radius new_radius relative_gain status gain_over_sent'.split()); w.writerows(rows)
    with zipfile.ZipFile(S/'batch3.zip', 'w', zipfile.ZIP_DEFLATED) as z:
        for q in rows: z.write(out/f'{q[0]}{q[1]}.pck', f'{q[0]}{q[1]}.pck')
    print('invalid:', bad or 'none')
    for s in ('new', 'better than sent'): print(s, sum(q[5] == s for q in rows), {k: sum(q[5] == s and q[0] == k for q in rows) for k in KINDS})
else: raise ValueError('refine or check')
