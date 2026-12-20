"""Count rules that preserve the exact observed trajectories, not arbitrary routes."""
from precedent import CLASSES, shape
from seeds import J, ROOT, RULE, step
from verify_seed import tick


def trace(seed,steps):
    s=set(seed)
    seen={CLASSES[i] for i in range(512) if i.bit_count()<2}
    for _ in range(steps):
        for x in range(min(x for x,y in s)-1,max(x for x,y in s)+2):
            for y in range(min(y for x,y in s)-1,max(y for x,y in s)+2):
                mask=sum(1<<k for k in range(9) if (x+k%3-1,y+k//3-1) in s)
                seen.add(CLASSES[mask])
        assert step(s)==tick(s)
        s=step(s)
    return seen


def family():
    all_classes=set(CLASSES.values())
    assert len(all_classes)==102
    fixed=trace(J,8)
    assert len(fixed)==59
    for name in ('short','long'):
        seed=shape((ROOT/(name+'.rle')).read_text().splitlines()[-1])
        fixed.update(trace(seed,2 if name=='short' else 9))
        print(name,len(fixed),'fixed;',len(all_classes-fixed),'free;',2**len(all_classes-fixed),'rules')
    # Flip every individual class. A constrained class must break a path or violate
    # the low-population convention. Every free class must leave all paths intact.
    from precedent import evolve
    on={k for k,x in enumerate(RULE) if x}
    for kind in all_classes:
        test=on^{k for k,v in CLASSES.items() if v==kind}
        ok=not any(k.bit_count()<2 for k in test)
        for code,n in [('short',10),('long',17)]:
            s=shape((ROOT/(code+'.rle')).read_text().splitlines()[-1])
            for _ in range(n):
                nxt=step(s)
                if evolve(s,test)!=nxt:
                    ok=False
                    break
                s=nxt
        assert ok==(kind not in fixed)
    return len(fixed)


if __name__=='__main__':
    family()
