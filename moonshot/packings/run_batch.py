"""Resumable search over many (container, N). Every entry keeps its best packing in BEST and one line per run in LOG.
usage: python run_batch.py --limit 560 --time 25 --pass 1 kind:a-b[:step] ...
Several copies may run at once: an entry is claimed with a lock file per pass."""
import argparse, os, pathlib, subprocess, sys, time
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import boxes
HERE = pathlib.Path(__file__).resolve().parent
KEEP = HERE.parents[1]/'.moonshot-local'/'packings'; BEST = KEEP/'best'; LOG = KEEP/'runs.csv'; LIVE = boxes.SCRATCH/'live'; CLAIM = boxes.SCRATCH/'claims'
EXE = boxes.SCRATCH/'bin'/'pack2d.exe'

def best_r(kind, n):
    f = BEST/kind/f'{kind}{n}.txt'
    try: return float(f.read_text().split(None, 1)[0])
    except (OSError, ValueError, IndexError): return 0.0

def one_pass(argv=None):
    p = argparse.ArgumentParser(); p.add_argument('--limit', type=float, default=560); p.add_argument('--time', type=float, default=25)
    p.add_argument('--pass', dest='ps', default='1'); p.add_argument('--seed', type=int, default=1); p.add_argument('--stall', type=int, default=300)
    p.add_argument('--resume', type=int, default=1); p.add_argument('--skip-hits', type=int, default=0); p.add_argument('jobs', nargs='+'); a = p.parse_args(argv)
    t0 = time.time(); CLAIM.mkdir(parents=True, exist_ok=True); (boxes.SCRATCH/'jobs').mkdir(exist_ok=True)
    todo = []; sat = {}
    for s in a.jobs:
        q = s.split(':'); kind = q[0]
        for part in q[1].split(','):
            u, _, v = part.partition('-'); todo += [(kind, n) for n in range(int(u), int(v or u)+1, int(q[2]) if len(q) > 2 else 1)]
    done = 0; tabs = {}
    fin = set()
    if LOG.exists():
        for l in LOG.read_text().splitlines():
            q = l.split(',')
            if len(q) > 8:
                fin.add((q[1], q[2], int(q[3])))
                if a.skip_hits and int(q[7]) >= a.skip_hits: sat[(q[2], int(q[3]))] = float(q[5])
    for kind, n in todo:
        if time.time()-t0 > a.limit-a.time-3: print('time limit reached, run again to continue'); break
        c = CLAIM/f'{a.ps}_{kind}{n}'
        if (a.ps, kind, n) in fin: continue
        if (kind, n) in sat and sat[(kind, n)] >= best_r(kind, n)*(1-3e-8): continue      # found often enough: leave it
        if c.exists() and time.time()-c.stat().st_mtime > 2*a.time+60: c.unlink()        # left over from a killed run
        try: os.close(os.open(c, os.O_CREAT | os.O_EXCL))
        except FileExistsError: continue
        if kind not in tabs: tabs[kind] = boxes.table(kind)
        listed = float(tabs[kind].get(n, 0) or 0); mine = best_r(kind, n); ref = max(listed, mine)
        out = BEST/kind/f'{kind}{n}.txt'; out.parent.mkdir(parents=True, exist_ok=True); tmp = boxes.SCRATCH/'jobs'/f'{a.ps}_{kind}{n}.out'
        kw = dict(stall=a.stall, quiet=1)
        if mine and a.resume: kw['start'] = out.as_posix()
        if not ref: ref = guess(kind, n)
        j = boxes.SCRATCH/'jobs'/f'{a.ps}_{kind}{n}.txt'
        boxes.job(kind, n, tmp.as_posix(), ref, a.time, a.seed+hash_(a.ps), j, **kw)
        r = subprocess.run([str(EXE), str(j)], capture_output=True, text=True)
        line = [x for x in r.stdout.splitlines() if x.startswith('RESULT')]
        if not line: print(kind, n, 'failed', r.stderr[-200:]); c.unlink(); continue
        w = line[0].split(); d = dict(zip(w[1::2], w[2::2])); new = float(d['best'])
        if new > mine*(1+1e-10) and tmp.exists(): os.replace(tmp, out)
        gain = new/listed-1 if listed else 0
        with open(LOG, 'a') as f: f.write(f"{time.strftime('%Y-%m-%dT%H:%M:%S')},{a.ps},{kind},{n},{listed!r},{new!r},{gain:.4e},{d['hits']},{d['starts']},{d['hops']},{d['tbest']},{d['time']}\n")
        print(f"{kind}{n} listed {listed:.12f} found {new:.12f} gain {gain:+.3e} hits {d['hits']}/{d['starts']} tbest {d['tbest']}{'   ***' if gain > 1e-8 else ''}", flush=True); done += 1
    print('entries done', done, 'seconds', round(time.time()-t0)); return done

def hash_(s): return sum(ord(c)*31**i for i, c in enumerate(s)) % 100000
def guess(kind, n):
    b = boxes.box(kind); k = len(b['verts']); v = b['verts']
    area = boxes.math.pi*b['arc']**2 if b['arc'] else abs(sum(v[i][0]*v[(i+1) % k][1]-v[(i+1) % k][0]*v[i][1] for i in range(k)))/2
    return (0.84*area/(n*boxes.math.pi))**.5
def fetch_live(kinds):
    """re-read the public radius and author tables (one request at a time); keeps the last copy if the site does not answer"""
    import urllib.request
    LIVE.mkdir(parents=True, exist_ok=True)
    for k in kinds:
        for what in ('radius', 'author'):
            try:
                q = urllib.request.Request(f'https://www.packomania.com/{k}/txt/{what}.txt', headers={'User-Agent': 'python-requests'})
                d = urllib.request.urlopen(q, timeout=60).read()
                if len(d) > 200: (LIVE/f'{k}_{what}.txt').write_bytes(d)
            except OSError as e: print('table not refreshed:', k, what, e)
            time.sleep(1)

def finish():
    """refine every improvement, check it with the separate 50-digit program, write records.csv"""
    subprocess.run([sys.executable, str(HERE/'refine.py'), 'all'])
    f = sorted(str(p) for p in (HERE/'pck').glob('*.pck'))
    if f: subprocess.run([sys.executable, str(HERE/'check50.py'), '--csv', str(HERE/'records.csv'), '--live', str(LIVE)]+f)

def main():
    # --hours H --time T jobs...: pass after pass with growing time per entry, live tables re-read before each pass, refined and
    # checked at the end. Kill it any time: start the same line again and it goes on. --finish: only the last step.
    v = sys.argv[1:]
    if v[:1] == ['--finish']: finish(); return
    if '--hours' not in v: one_pass(); return
    i = v.index('--hours'); end = time.time()+3600*float(v[i+1]); v = v[:i]+v[i+2:]
    i = v.index('--time'); base = float(v[i+1]); v = v[:i]+v[i+2:]; k = 0; kinds = sorted({s.split(':')[0] for s in v if ':' in s})
    while time.time() < end-base-5:
        k += 1; t = base*min(k, 8); fetch_live(kinds)
        one_pass(['--limit', str(end-time.time()), '--time', str(t), '--pass', f'u{k}', '--seed', str(k), '--skip-hits', '4']+v)
    fetch_live(kinds); finish()
if __name__ == '__main__': main()
