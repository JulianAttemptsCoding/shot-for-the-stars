"""Verify the saved JavaScript run against binary long addition without using its simulator."""
from hashlib import sha256
from pathlib import Path
from itertools import product
R=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError('Checks require assertions')
def main():
    lines=(R/'engine-validation.txt').read_text().splitlines()
    assert len(lines)==8
    engine=(R/'engine.js').read_bytes()
    fingerprint=sha256(engine).hexdigest()
    assert lines[-1].endswith(fingerprint)
    assert (R.parent/'Knight-Calculator.html').read_bytes().count(engine)==1
    cases=steps=0
    for n,line in enumerate(lines[:7],start=1):
        width,count,ticks,signature=line.split()
        assert [int(width),int(count),int(ticks)]==[n,4**n,4**n*(471*n+26)]
        digest=sha256()
        for a,b in product(range(1<<n),repeat=2):
            carry=0
            stage=[]
            for i in range(n):
                pair=((a>>i)&1)+((b>>i)&1)+carry
                carry,bit=divmod(pair,2)
                stage.append(2*bit+carry)
            assert a+b==(carry<<n)+sum((item//2)<<i for i,item in enumerate(stage))
            digest.update(bytes([*stage,a+b]))
        assert digest.hexdigest()==signature,(n,digest.hexdigest(),signature)
        cases+=int(count)
        steps+=int(ticks)
    assert lines[-1].startswith(f'PASS {cases} input pairs.')
    print('PASS',cases,'width-specific input pairs,',steps,'updates, all seven digests and embedded engine match')
if __name__=='__main__':main()
