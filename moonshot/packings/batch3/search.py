"""Third search: long, unattended, resumable; start several copies, they share the work through lock files.
usage: search.py init            read the live tables, seed with the best packings of batches 1 and 2
       search.py run HOURS       passes of 20, 40, 60 ... s per entry until HOURS are over, or a file STOP appears in the work folder
Entries already sent in batches 1 and 2 are searched too: a better one replaces the older file."""
import os, sys, pathlib, time, shutil, random
from urllib.request import Request, urlopen
HERE = pathlib.Path(__file__).resolve().parent; LAD = pathlib.Path(os.environ['LOCALAPPDATA'])/'moonshot-work'; S = LAD/'pack3'
os.environ['PACK_SCRATCH'] = str(S); sys.path.insert(0, str(HERE.parent))
import run_batch as batch, boxes
batch.BEST, batch.LOG = S/'best', S/'runs.csv'
KINDS = ['ctd', 'crd', 'cno', 'cdd', 'cdc', 'chd', 'chp', 'coc']
def refresh(kinds=KINDS):
    batch.LIVE.mkdir(parents=True, exist_ok=True)
    for k in kinds:
        for what in ('radius', 'author'):
            b = urlopen(Request(f'https://www.packomania.com/{k}/txt/{what}.txt', headers={'User-Agent': 'python-requests'}), timeout=40).read()
            assert any(l.split()[:1] == [b'20'] for l in b.splitlines()), (k, what)
            (batch.LIVE/f'{k}_{what}.txt').write_bytes(b); time.sleep(.5)
def jobs():
    done = {p.stem for d in ('pck', 'batch2/pck') for p in (HERE.parent/d).glob('*.pck')}
    J = [(k, n) for k in KINDS for n in boxes.table(k) if 45 <= n <= 120]
    new = [q for q in J if f'{q[0]}{q[1]}' not in done]; old = [q for q in J if f'{q[0]}{q[1]}' in done]
    random.Random(5).shuffle(new); random.Random(6).shuffle(old); return [f'{k}:{n}' for k, n in new+old], len(new), len(old)
if __name__ == '__main__':
    if sys.argv[1] == 'init':
        refresh(); n = 0
        for src in (HERE.parents[2]/'.moonshot-local/packings/best', LAD/'pack2/best'):
            for f in src.glob('*/*.txt'):
                d = S/'best'/f.parent.name/f.name
                if not d.exists(): d.parent.mkdir(parents=True, exist_ok=True); shutil.copy(f, d); n += 1
        J, a, b = jobs(); print('seeded', n, '| not yet improved', a, '| improved before', b)
    else:
        end = time.time()+3600*float(sys.argv[2]); J, *_ = jobs(); k = 0
        while time.time() < end and k < 12:
            k += 1; t = 20*k
            for i in range(0, len(J), 8):                       # small groups, so that STOP is seen soon
                if (S/'STOP').exists() or time.time() > end-t-5: sys.exit('stopped')
                batch.one_pass(['--limit', str(end-time.time()), '--time', str(t), '--pass', f'b3p{k}', '--seed', str(900+k), '--skip-hits', '4']+J[i:i+8])
