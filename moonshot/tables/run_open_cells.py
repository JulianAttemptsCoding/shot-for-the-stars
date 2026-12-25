"""Unattended search over the open cells of Brouwer's mixed binary/ternary table. Resumable.
First tries to reproduce closed cells (control), then cycles through the open ones, smallest spaces first, with a new seed in every pass.
Any code larger than the table's lower bound is checked by check_mixed.py, which reads only the code file.
usage: run_open_cells.py EXE cells.csv OUTDIR --hours H [--sec 60] [--control 16] [--maxpoints 300000]"""
import argparse, csv, pathlib, re, subprocess, sys, time
p = argparse.ArgumentParser(); p.add_argument('exe'); p.add_argument('cells'); p.add_argument('out'); p.add_argument('--hours', type=float); p.add_argument('--sec', type=int, default=60)
p.add_argument('--control', type=int, default=16); p.add_argument('--maxpoints', type=int, default=300000); a = p.parse_args(); T0 = time.time(); END = T0 + a.hours * 3600
O = pathlib.Path(a.out); O.mkdir(parents=True, exist_ok=True); CHECK = pathlib.Path(__file__).with_name('check_mixed.py')
C = [{k: int(r[k]) for k in ('d', 'm', 'n', 'lower', 'upper')} for r in csv.DictReader(open(a.cells)) if r['lower'].isdigit() and r['upper'].isdigit()]
C = [dict(c, pts=2 ** c['m'] * 3 ** c['n']) for c in C if c['m'] > 0 and c['n'] > 0 and c['d'] >= 3]; C = [c for c in C if c['pts'] <= a.maxpoints]
def run(c, sec, seed, target):
    f = O / f"N_{c['m']}_{c['n']}_{c['d']}"; r = subprocess.run([a.exe, str(c['m']), str(c['n']), str(c['d']), str(sec), str(seed), str(f), f'target={target}', 'cap=20000000'], capture_output=True, text=True, creationflags=0x40)
    m = re.search(r'best (\d+) groups', r.stdout); return (int(m[1]) if m else -1), f
def log(name, row): new = not (O / name).exists(); h = open(O / name, 'a', newline=''); w = csv.writer(h); new and w.writerow(row.keys()); w.writerow(row.values()); h.close()
def check(f, c): r = subprocess.run([sys.executable, '-I', str(CHECK), str(f) + '.best', str(c['m']), str(c['n']), str(c['d'])], capture_output=True, text=True); return ' '.join(r.stdout.split())[-160:]
Z = sorted((c for c in C if c['lower'] == c['upper'] and 12 <= c['lower'] <= 400), key=lambda c: c['pts']); Z = Z[::max(1, len(Z) // max(1, a.control))][:a.control]; hit = 0
for i, c in enumerate(Z):
    b, f = run(c, 20, 1 + i, c['lower']); hit += b == c['lower']; log('control.csv', dict(time=time.strftime('%H:%M:%S'), **c, best=b, reached=b == c['lower'], check=check(f, c)))
print(f'control: {hit} of {len(Z)} closed cells reproduced in 20 s each', flush=True)
Q = sorted((c for c in C if c['lower'] < c['upper']), key=lambda c: c['pts']); best = {}; k = 0; print('open cells in range:', len(Q), flush=True)
while Q and time.time() < END:
    c = Q[k % len(Q)]; ps = k // len(Q); b, f = run(c, min(a.sec, max(5, int(END - time.time()))), 1000 * (ps + 1) + k % len(Q), c['upper']); key = (c['d'], c['m'], c['n']); old = best.get(key, 0); best[key] = max(old, b); k += 1
    log('results.csv', dict(time=time.strftime('%H:%M:%S'), run=ps, **c, best=b))
    if b > c['lower'] and b > old: s = check(f, c); log('improved.csv', dict(time=time.strftime('%d %b %H:%M'), **c, best=b, check=s)); print('LARGER THAN TABLE', c, b, s, flush=True)
low = {(c['d'], c['m'], c['n']): c['lower'] for c in Q}
print(f'runs {k}, cells tried {len(best)}, equal to the table {sum(best[x] == low[x] for x in best)}, larger {sum(best[x] > low[x] for x in best)}, below {sum(best[x] < low[x] for x in best)}')
