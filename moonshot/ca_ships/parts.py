"""Does a find split into parts that never touch? Then each part is a ship by itself and the smaller part is the real record.
usage: python parts.py CHECKED.csv"""
import sys,csv
from verify import *
def groups(c):
    c=set(c); out=[]
    while c:
        st=[c.pop()]; g=set(st)
        while st:
            x,y=st.pop()
            for q in [q for q in c if abs(q[0]-x)<=4 and abs(q[1]-y)<=4]: c.discard(q); g.add(q); st.append(q)
        out.append(frozenset(g))
    return out
if __name__=='__main__':
    R=[]
    for r in csv.DictReader(open(sys.argv[1],encoding='utf8')):
        B,S=parse_rule(r['rule_min']); c=parse_rle(r['rle']); p=int(r['period']); ph=[c]
        for _ in range(p-1): ph.append(step(ph[-1],B,S))
        split=None
        for t,q in enumerate(ph):
            G=groups(q)
            if len(G)>1:
                res=[analyse(g,B,S,maxp=4*p,periods=3) for g in G]; ok=[(a['dx'],a['dy'],a['p'],a['pop'],rle(a['cells'])) for a in res if a and (a['dx'] or a['dy'])]
                if ok: split=(t,[len(g) for g in G],ok); break
        print(f"({r['dx']},{r['dy']})c/{p}",r['cells'],'cells: parts that fly alone:',split); a=analyse(c,B,S,periods=1); R.append(((r['dx'],r['dy'],p),a))
    ok=lambda a,b: not(a['Bmin']-b['Bmax'] or b['Bmin']-a['Bmax'] or a['Smin']-b['Smax'] or b['Smin']-a['Smax'])
    print('pairs that work in one common rule:',[(i[0],j[0]) for n,i in enumerate(R) for j in R[:n] if ok(i[1],j[1])])
