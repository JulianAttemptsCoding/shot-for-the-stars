"""Validate the transition changes listed by the full archive scan."""
import csv
from pathlib import Path
import sys
from verify import labels,get,parse,replay,cells


def main(folder):
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    keys=labels(get(folder,'python-lifelib-2.5.6.tar.gz',False))
    records=get(folder,'GlidINT.txt',False).decode('ascii').splitlines()
    with Path(__file__).with_name('intervals.csv').open() as f:
        checks={r['id']:r for r in csv.DictReader(f)}
    assert len(checks)==29
    for line in records:
        x,y,p,n,lo,hi,body,i=line.rstrip(',').split(' : ')
        if i not in checks:
            continue
        audit=checks.pop(i)
        seed=cells(body)
        a=parse(lo,keys)^set(audit['lower_flips'].split())
        b=parse(hi,keys)^set(audit['upper_flips'].split())
        states,seen=replay(seed,a,keys,int(p))
        assert a<=seen and b==a|(set(keys)-seen)
        assert states==replay(seed,b,keys,int(p))[0]
        assert min(map(len,states))==int(audit['minimum'])
        shifts={complex(u*s,v*t) for u,v in [(int(x),int(y)),(int(y),int(x))]
                for s in (-1,1) for t in (-1,1)}
        assert any(states[-1]=={v+d for v in seed} for d in shifts)
        if 'lower_fails' not in audit['flags']:
            assert states==replay(seed,parse(lo,keys),keys,int(p))[0]
        if 'upper_fails' not in audit['flags']:
            assert states==replay(seed,parse(hi,keys),keys,int(p))[0]
    assert not checks
    print('All 29 flagged intervals checked against the external lookup table.')


if __name__=='__main__':
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path('data'))
