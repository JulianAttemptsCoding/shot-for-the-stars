"""Look for an actual XNOR output clock that survives the sum-zero cases."""
import sys, csv, itertools
from pathlib import Path
HERE=Path(__file__).resolve().parent
COLL=HERE.parent/'knight_collisions'
sys.path.insert(0,str(COLL))
from kinetics import A,step,transform,shift,sub,mul,trans,Track,path,touching
from scatter import C,key,split_forever

def clock(g,q,r=(0,0)):
    return Track([shift(transform(A(i+q),g),r) for i in range(8)],trans(A.d,g))
def refl(s):return frozenset((x,10-y) for x,y in s)
B=Track([refl(A(t)) for t in range(8)],(2,-1))
def carry(t):return shift(C(t-13),(3,2))
def past(a,b):
    d=sub(a.d,b.d)
    axis=max([0,1],key=lambda k:abs(d[k]))
    assert d[axis]
    z=1 if d[axis]>0 else -1
    for j in range(-8,0):
        u,v=a(j),b(j)
        edge=max(z*p[axis] for p in u)+2
        while min(z*p[axis] for p in v)<=edge:
            if touching(u,v):return False
            v=shift(v,d)
    return True

def cancel_pairs():
    keys=set()
    for row in csv.DictReader((COLL/'scattering.csv').open()):
        if row['pair']!='JJ' or row['result']!='empty':continue
        g,q,t,x,y=[int(row[k]) for k in ('g','q','t','rx','ry')]
        keys.add(key(A(t),clock(g,q,(x,y))(t)))
    assert len(keys)==433
    for g in (1,2,3,5,6,7):
        for q in range(8):
            d=clock(g,q)
            da=sub(A.d,d.d)
            db=sub(B.d,d.d)
            aa=[(t,r) for t,r,u,v in A.encounters(d) if key(u,v) in keys]
            bb=[(t,r) for t,r,u,v in B.encounters(d) if key(u,v) in keys]
            det=da[1]*db[0]-da[0]*db[1]
            assert det
            for (t1,r1),(t2,r2) in itertools.product(aa,bb):
                dx,dy=sub(r2,r1)
                i=db[0]*dy-db[1]*dx
                j=da[0]*dy-da[1]*dx
                if i%det or j%det:continue
                u,v=i//det,j//det
                if min(u,v)<0:continue
                r=sub(r1,mul(da,-u))
                assert r==sub(r2,mul(db,-v))
                yield g,q,r,t1+8*u,t2+8*v

def bypass(a,b,d):
    assert past(a,d) and past(b,d)
    # First check the actual combined dynamics. Transparent encounters are allowed.
    s=a(0)|b(0)|d(0)
    for t in range(161):
        if t>=13 and t%20==0:
            if s==carry(t)|d(t):
                axial=Track([carry(t+i) for i in range(5)],(2,0))
                other=Track([d(t+i) for i in range(8)],d.d)
                if split_forever(axial,other):
                    return t
        s=step(s)
        if len(s)<7:return None

if __name__=='__main__':
    pairs=list(cancel_pairs())
    print('two cancellations',len(pairs),flush=True)
    solutions=[]
    for g,q,r,ta,tb in pairs:
        d=clock(g,q,r)
        h=bypass(A,B,d)
        if h:
            final=[]
            for a in (A,B):
                s=a(0)|d(0)
                for t in range(201):
                    if not s:break
                    s=step(s)
                assert not s
                final.append(t)
            solutions.append((max([h,*final]),g,q,*r,ta,tb,*final))
    print('solutions',len(solutions),sorted(solutions)[:10])
    with (HERE/'xnor.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow('check_tick,g,q,x,y,contact_a,contact_b,zero_a,zero_b'.split(','))
        w.writerows(sorted(solutions))
