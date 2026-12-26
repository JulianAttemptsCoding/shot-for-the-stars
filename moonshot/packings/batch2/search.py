"""Run in the shared slot. Use a separate workspace and omit all batch-one keys."""
import csv, os, sys, pathlib, time, subprocess
from urllib.request import Request, urlopen

HERE = pathlib.Path(__file__).resolve().parent
S = pathlib.Path(os.environ['LOCALAPPDATA'])/'moonshot-work'/'pack2'
os.environ['PACK_SCRATCH'] = str(S)
sys.path.insert(0, str(HERE.parent))
import run_batch as batch
import boxes
batch.BEST, batch.LOG = S/'best', S/'runs.csv'
first = {p.stem for p in (HERE.parent/'pck').glob('*.pck')}
kinds = ['cno','cdd','chp','coc','cdc','chd']

def refresh(names):
    batch.LIVE.mkdir(parents=True, exist_ok=True)
    for k in names:
        for what in ('radius','author'):
            url = f'https://www.packomania.com/{k}/txt/{what}.txt'
            with urlopen(Request(url, headers={'User-Agent':'python-requests'}), timeout=18) as response:
                body = response.read()
            assert any(l.split()[:1]==[b'20'] for l in body.splitlines()), url
            (batch.LIVE/f'{k}_{what}.txt').write_bytes(body)
            time.sleep(1)

if __name__=='__main__':
    if sys.argv[1]=='refresh':
        refresh(sys.argv[2:] or kinds)
    elif sys.argv[1]=='search':
        assert batch.EXE.is_file()
        jobs = [f'{k}:{n}' for n in range(120,49,-1) for k in kinds
                if (batch.LIVE/f'{k}_radius.txt').exists() and n in boxes.table(k)
                and f'{k}{n}' not in first]
        print(len(jobs), 'eligible')
        batch.one_pass(['--limit','460','--time','6','--pass','second','--seed','1841']+jobs)
    else:
        raise ValueError('use refresh or search')
