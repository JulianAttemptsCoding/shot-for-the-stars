"""Uniform one-bit period certificate. The input carry is fixed to zero."""
import csv
from pathlib import Path
from itertools import product
from recovery import history, WORDS, masks, MAX
from stream_bound import interval, verify_active, verify_free, active_states
import independent as a
from audit_slope import evolve


def approaches():
    # Negative relative times prior to the first ordinary file tick.
    # The velocity projection leaves relatively few candidate gaps.
    tests=0
    for k,l in product(a.LANES,repeat=2):
        v,w=a.velocity[k],a.velocity[l]
        q,s,lo,hi=interval(k,l)
        for d in [120,*range(168,918)]:
            if not lo<=q*d<=hi:
                continue
            # If the drifts differ, one component bounds the look-back.
            if v==w:
                past=37
            else:
                axis=0 if v[0]!=w[0] else 1
                past=(16+abs(d*w[axis])+max(abs(p[axis]) for p in a.offset[k])
                       +max(abs(p[axis]) for p in a.offset[l]))//abs(v[axis]-w[axis])
            # Eight phase pairs. For t=r-8j, difference is p-z-j(v-w).
            for r in range(-37,-29):
                if -r>past:
                    continue
                for p,z in product(a.lane(k,r),a.lane(l,r-d)):
                    small,big=0,(past+r)//8
                    for axis in (0,1):
                        x=p[axis]-z[axis]
                        step=v[axis]-w[axis]
                        if step<0:
                            step,x=-step,-x
                        if step:
                            small=max(small,-((2-x)//step))
                            big=min(big,(x+2)//step)
                        elif abs(x)>2:
                            big=-1
                    assert small>big,(k,l,d,r,p,z,small,big)
                tests+=1
    print('Earlier approach checks',tests,flush=True)


def universal():
    # For 168 through 917, compute all possible times when some two
    # isolated words can touch. Inputs may differ at every tick in this
    # envelope. Noncontact therefore covers every fixed input pair.
    upper=917
    def union(t):
        if t<0:
            return a.initial((1,1,0),t)
        if t>=468:
            return a.lane('P',t)|a.lane('G',t)
        return a.EMPTY.union(*(history(w)[t] for w in WORDS))

    old={}
    for t in range(-29,468+upper):
        bit=1<<(t+29)
        for center in masks(union(t)):
            old[center]=old.get(center,0)|bit
    touch=0
    for u in range(-29-upper,468):
        seen=0
        for center in masks(union(u)):
            seen|=old.get(center,0)
        touch |= seen>>(u+29) if u>=-29 else seen<<(-29-u)
    assert not touch & ((1<<(upper+1))-(1<<168))
    assert touch>>120 & 1
    # At the end and forever after, both pulses are P or G. Their
    # equal horizontal speeds make x-separation time-independent.
    for k,l in product('PG',repeat=2):
        left=min(p[0] for p in a.offset[k])-max(p[0] for p in a.offset[l])
        right=max(p[0] for p in a.offset[k])-min(p[0] for p in a.offset[l])
        assert left+336>16
        assert left+240>16 or right+240 < -16
    print('No shared windows for gaps 168 through 917',flush=True)


def exceptional():
    shared=0
    for old,new in product(WORDS,repeat=2):
        p=history(old)[-29]
        q=history(new)[-149]
        assert not a.halo(p)&q
        for t in range(-29,468+120):
            p,q=history(old)[t],history(new)[t-120]
            if not (masks(p).keys() & masks(q).keys()):
                continue
            shared+=1
            assert evolve(p|q)==history(old)[t+1]|history(new)[t-119]
    print('Gap 120 shared pair-frames, all silent',shared,flush=True)


def lower():
    # The recorded finite census checks actual final cells. Any period
    # missing a pair at launch fails the separated-input requirement.
    rows=list(csv.DictReader((Path(__file__).parent/'recovery-census.csv').read_text().splitlines()))
    counts=[]
    for d in range(1,168):
        valid=[r for r in rows if int(r['gap'])==d]
        assert len(valid)==len({(r['earlier'],r['later']) for r in valid})
        if len(valid)<16:
            counts.append('launch')
        elif any(int(r['extra'])+int(r['missing']) for r in valid):
            counts.append('failure')
        else:
            counts.append('success')
    assert [d for d,c in enumerate(counts,1) if c=='success']==[120]
    print('Below 168, launch exclusions and final failures',counts.count('launch'),counts.count('failure'))


if __name__=='__main__':
    approaches()
    universal()
    exceptional()
    lower()
    verify_free()
    verify_active(active_states())
