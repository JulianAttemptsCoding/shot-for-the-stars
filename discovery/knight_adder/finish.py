"""Finish the single-rail half adder with a second supplied clock."""
from route import *
D=clock(1,1,(15,-24))
def options():
    for row in csv.DictReader((COLL/'scattering.csv').open()):
        if row['pair']!='JJ' or row['result']!='empty':continue
        g,q,t,x,y=[int(row[k]) for k in ('g','q','t','rx','ry')]
        if g!=1:continue
        for n in range(20,31):
            h=8*n+t-1
            if h<167:continue
            j,r=divmod(q+1,8)
            e=clock(0,r,(15+y-n+2*j,-24+x+n+j))
            assert touching(D(h),e(h))
            yield h+int(row['tick']),h,r,15+y-n+2*j,-24+x+n+j,e

def past_ok(e):
    if e.d==A.d and any(touching(A(t),e(t)) for t in range(8)):return False
    return past(B,e) and past(D,e)

def result(e,stop):
    for x,y in [(0,0),(1,0),(0,1),(1,1)]:
        s=D(0)|e(0)|(A(0) if x else set())|(B(0) if y else set())
        for _ in range(stop):s=step(s)
        want=carry(stop) if x*y else (e(stop) if x!=y else set())
        if s!=want:return False
    return True
if __name__=='__main__':
    for stop,h,r,x,y,e in sorted(options(),key=lambda u:u[:5]):
        if past_ok(e) and result(e,stop):
            print(stop,h,r,x,y,'matched',flush=True)
            break
    else:print('none')
