"""Count known and missing speeds per period in the 5S database (speedydelete/sssss data files).
usage: python gaps.py DATA_DIR [space] [maxperiod]      DATA_DIR holds data_<space>_<part>.sss"""
import sys,collections,pathlib
def load(d,space):
    out={}
    for part in ('orthogonal','diagonal','oblique'):
        f=pathlib.Path(d)/f'data_{space}_{part}.sss'
        if not f.exists(): continue
        for l in open(f,encoding='utf8',errors='replace'):
            a=l.rstrip('\n').split(', ')
            if len(a)<6 or l[0]=='#': continue
            k=(int(a[2]),int(a[3]),int(a[4])); p=int(a[0])
            if k not in out or p<out[k][0]: out[k]=(p,a[1],a[5])
    return out
B0=('intb0','otb0'); INT=('int','ot','intb1e','intnos','int1dt')
def possible(space,x,y,p):
    if space=='hrotr2': return x<=2*p and x+y<=3*p
    if space in B0: return x+y<=1.5*p and p%2==0 and (x,y,p)!=(2,1,2)
    if x+y>p: return False
    if space in INT and x<p and (p+y)/(p-x)>11: return False
    if space=='intb1e' and x<p and (p+2*y)/(p-x)>8: return False
    return True
def speeds(space,p):
    m=2*p if space=='hrotr2' else int(1.5*p) if space in B0 else p
    return [(x,y) for x in range(1,m+1) for y in range(0,x+1) if possible(space,x,y,p)]
if __name__=='__main__':
    d=sys.argv[1]; spaces=[sys.argv[2]] if len(sys.argv)>2 else ['int','intb0','ot','otb0','intgen','otgen','hrotr2','intb1e','intnos','int1dt']
    P=int(sys.argv[3]) if len(sys.argv)>3 else 40
    for s in spaces:
        D=load(d,s); print(f'== {s}: {len(D)} speeds; max period {max(k[2] for k in D)}')
        for p in range(1,P+1):
            S=speeds(s,p); 
            if not S: continue
            miss=[(x,y) for x,y in S if (x,y,p) not in D]
            pops=collections.Counter(D[(x,y,p)][0] for x,y in S if (x,y,p) in D)
            extra=[k for k in D if k[2]==p and (k[0],k[1]) not in S]
            print(f'p{p}: {len(S)-len(miss)}/{len(S)} known; pops {dict(sorted(pops.items())[:12])}'+(f'; missing {miss[:14]}{" ..." if len(miss)>14 else ""}' if miss else '')+(f' EXTRA {extra[:3]}' if extra else ''))
