"""Summarise Packomania tables: who holds which record. usage: python survey.py <dir with *_radius.txt and *_author.txt>"""
import sys, pathlib, re, collections
D = pathlib.Path(sys.argv[1])

def table(p):
    r, a = {}, {}
    for line in (D/f'{p}_radius.txt').read_text(errors='replace').splitlines():
        q = line.split()
        if len(q) >= 2 and q[0].isdigit():
            r[int(q[0])] = q[1]
    f = D/f'{p}_author.txt'
    if f.exists():
        for line in f.read_bytes().decode('latin-1').splitlines():
            q = line.split(None, 1)
            if len(q) == 2 and q[0].isdigit():
                a[int(q[0])] = q[1].strip()
    return r, a

if __name__ == '__main__':
    names = sys.argv[2:] or sorted({f.name.rsplit('_', 1)[0] for f in D.glob('*_radius.txt')})
    for p in names:
        r, a = table(p)
        if not r:
            print(p, 'no data'); continue
        c = collections.Counter(a.get(n, '?') for n in r)
        print(f'== {p}: {len(r)} entries, N {min(r)}..{max(r)}')
        for k, v in c.most_common(14):
            ns = [n for n in r if a.get(n, '?') == k]
            print(f'   {v:5d}  {k[:70]:70s} N {min(ns)}..{max(ns)}')
