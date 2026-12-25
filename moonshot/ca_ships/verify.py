"""Independent check of range-2 outer-totalistic ships, plain Python sets, no code shared with r2search.cpp.
usage: python verify.py DATA_DIR OUT.csv FIND_FILE...      DATA_DIR = folder with data_hrotr2_*.sss of the 5S database
Rules: next state of a cell depends on its own state and on the number n of live cells among the other 24 of its 5x5 box."""
import sys,re,csv,random,glob,collections
NB=[(i,j) for i in range(-2,3) for j in range(-2,3) if (i,j)!=(0,0)]
def parse_rle(s):
    x=y=0; c=set(); n=''
    for ch in s:
        if ch.isdigit(): n+=ch; continue
        k=int(n or 1); n=''
        if ch=='b': x+=k
        elif ch=='o': c|={(x+i,y) for i in range(k)}; x+=k
        elif ch=='$': y+=k; x=0
        elif ch=='!': break
    return frozenset(c)
def rle(c):
    x0=min(x for x,y in c); y0=min(y for x,y in c); rows=collections.defaultdict(list); out=''; last=0
    for x,y in c: rows[y-y0].append(x-x0)
    f=lambda n,ch:(str(n) if n>1 else '')+ch
    for y in sorted(rows):
        if y>last: out+=f(y-last,'$'); last=y
        xs=sorted(rows[y]); p=0; i=0
        while i<len(xs):
            j=i
            while j+1<len(xs) and xs[j+1]==xs[j]+1: j+=1
            if xs[i]>p: out+=f(xs[i]-p,'b')
            out+=f(j-i+1,'o'); p=xs[j]+1; i=j+1
    return out+'!'
def nums(s):
    r=set()
    for t in s.split(','):
        if t: a,_,b=t.partition('-'); r|=set(range(int(a),int(b or a)+1))
    return r
def parse_rule(r): m=re.fullmatch(r'R2,C2,S([\d,\-]*?),?B([\d,\-]*)',r); return nums(m[2]),nums(m[1])
def ranges(s):
    s=sorted(s); o=[]; i=0
    while i<len(s):
        j=i
        while j+1<len(s) and s[j+1]==s[j]+1: j+=1
        o.append(str(s[i]) if i==j else f'{s[i]}-{s[j]}'); i=j+1
    return ','.join(o)
def rulestr(B,S): return f'R2,C2,S{ranges(S)},B{ranges(B)}'
def step(c,B,S,seen=None):
    n=collections.Counter((x+i,y+j) for x,y in c for i,j in NB); out=set()
    for q in c:
        k=n.get(q,0)
        if seen is not None: seen[1].add(k)
        if k in S: out.add(q)
    for q,k in n.items():
        if q not in c:
            if seen is not None: seen[0].add(k)
            if k in B: out.add(q)
    return frozenset(out)
def norm(c): x0=min(x for x,y in c); y0=min(y for x,y in c); return frozenset((x-x0,y-y0) for x,y in c),(x0,y0)
SYM=[lambda x,y:(x,y),lambda x,y:(-x,y),lambda x,y:(x,-y),lambda x,y:(-x,-y),lambda x,y:(y,x),lambda x,y:(-y,x),lambda x,y:(y,-x),lambda x,y:(-y,-x)]
def analyse(c,B,S,maxp=20000,periods=20):
    """first return to the start shape gives the true period; then the motion is repeated for `periods` periods"""
    s0,o0=norm(c); cur=c; ph=[]; seen=(set(),set())
    for t in range(1,maxp+1):
        ph.append(cur); cur=step(cur,B,S,seen)
        if not cur or len(cur)>4000: return None
        s,o=norm(cur)
        if s==s0: break
    else: return None
    p=t; d=(o[0]-o0[0],o[1]-o0[1]); z=cur
    for k in range(2,periods+1):
        for _ in range(p): z=step(z,B,S)
        s,o=norm(z)
        if s!=s0 or (o[0]-o0[0],o[1]-o0[1])!=(k*d[0],k*d[1]): return None
    area=lambda c:(max(x for x,y in c)-min(x for x,y in c)+1)*(max(y for x,y in c)-min(y for x,y in c)+1)
    best=min(range(p),key=lambda i:(len(ph[i]),area(ph[i])))
    f=next(f for f in SYM if f(*d)[0]>=f(*d)[1]>=0); m=norm(frozenset(f(x,y) for x,y in ph[best]))[0]
    nd=f(*d); Bmin,Smin=B&seen[0],S&seen[1]; Bmax=set(range(1,25))-(seen[0]-B); Smax=set(range(25))-(seen[1]-S)
    return dict(dx=nd[0],dy=nd[1],p=p,pop=len(m),w=max(x for x,y in m)+1,h=max(y for x,y in m)+1,maxpop=max(map(len,ph)),cells=m,phases=ph,Bmin=Bmin,Smin=Smin,Bmax=Bmax,Smax=Smax,orient=f)
def span(need,ban): # smallest contiguous interval containing `need` and avoiding `ban`
    if not need: return ()
    r=range(min(need),max(need)+1); return r if not set(r)&ban else None
def finds(fn): # raw r2search output, or the checked_auto.csv of unattended.py: (claimed speed and cells, B, S, pattern)
    if fn.endswith('.csv'):
        for r in csv.DictReader(open(fn,encoding='utf8')): B,S=parse_rule(r['rule_min']); yield (*map(int,re.findall(r'\d+',r['speed'])),int(r['cells'])),B,S,r['rle']
    else:
        for l in open(fn):
            a=l.rstrip('\n').split('\t')
            if len(a)>=12: yield tuple(map(int,a[:4])),*({i for i in range(25) if int(a[j],16)>>i&1} for j in (5,7)),a[9]
def database(d):
    db={}
    for f in glob.glob(d+'/data_hrotr2_*.sss'):
        if 'oscillator' in f: continue
        for l in open(f,encoding='utf8'):
            a=l.strip().split(', ')
            if len(a)>5: db[int(a[2]),int(a[3]),int(a[4])]=(int(a[0]),a[1],a[5])
    return db
if __name__=='__main__':
    db=database(sys.argv[1]); random.seed(1)
    ctl=random.sample([k for k in sorted(db) if k[2]<=60],60)+[k for k in db if k[2]<=12 and k[1]]; ok=0; bad=[]
    for k in ctl: # positive control: database entries must come back with their stated speed and population
        n,r,s=db[k]; B,S=parse_rule(r); a=analyse(parse_rle(s),B,S,periods=3)
        if a and (a['dx'],a['dy'],a['p'],a['pop'])==(*k,n): ok+=1
        else: bad.append((k,db[k],a and (a['dx'],a['dy'],a['p'],a['pop'])))
    print(f'positive control: {ok}/{len(ctl)} database ships reproduced',bad[:3])
    stored=collections.defaultdict(list)
    for k,(n,r,s) in db.items():
        c=parse_rle(s)
        for f in SYM: stored[norm(frozenset(f(x,y) for x,y in c))[0]].append(k)
    best={}; neg=[0,0]
    for fn in sys.argv[3:]:
        for claim,B,S,pat in finds(fn):
            r=analyse(parse_rle(pat),B,S)
            if not r: print('FAILS',claim,pat); continue
            if (r['dx'],r['dy'],r['p'],r['pop'])!=claim: print('DIFFERS from the search claim',claim,(r['dx'],r['dy'],r['p'],r['pop']))
            for t in sorted(r['Bmin'])[:1]: # negative control: removing a needed birth count must break the ship
                q=analyse(parse_rle(pat),B-{t},S,maxp=r['p']+1,periods=1); neg[1]+=1; neg[0]+=not(q and q['p']==r['p'] and (q['dx'],q['dy'])==(r['dx'],r['dy']))
            k=(r['dx'],r['dy'],r['p'])
            if 0 in r['Bmin']: print('B0, dropped',k); continue
            if k not in best or r['pop']<best[k]['pop']: best[k]=r
    print(f'negative control: {neg[0]}/{neg[1]} ships break when their lowest birth count is removed')
    w=csv.writer(open(sys.argv[2],'w',newline='',encoding='utf8')); w.writerow('dx dy period cells max_cells box status_5s known_cells same_reduced_speed_known phase_already_stored rule_min rule_max ltl_rule rle'.split())
    rows=[]
    import math
    for k,r in sorted(best.items(),key=lambda t:(t[0][2],t[0])):
        old=db.get(k); g=math.gcd(math.gcd(k[0],k[1]),k[2]); red=[(k[0]//g*m,k[1]//g*m,k[2]//g*m) for m in range(1,g) if (k[0]//g*m,k[1]//g*m,k[2]//g*m) in db]
        hit=sorted({q for c in r['phases'] for q in stored.get(norm(c)[0],[])}); hit=[q for q in hit if db[q][1] and (lambda b,s: r['Bmin']<=b<=r['Bmax'] and r['Smin']<=s<=r['Smax'])(*parse_rule(db[q][1]))]
        bi=span(r['Bmin'],set(range(25))-r['Bmax']); si=span(r['Smin'],set(range(25))-r['Smax'])
        ltl='' if bi is None or si is None else f"R2,C2,S{ranges(si)},B{ranges(bi)}"
        st='missing' if not old else ('smaller' if r['pop']<old[0] else 'not better'); 
        row=[*k,r['pop'],r['maxpop'],f"{r['w']}x{r['h']}",st,old[0] if old else '',';'.join('(%d,%d)c/%d'%q for q in red),';'.join(map(str,hit)),rulestr(r['Bmin'],r['Smin']),rulestr(r['Bmax'],r['Smax']),ltl,rle(r['cells'])]; w.writerow(row); rows.append(row)
        print('(%d,%d)c/%d'%k,*row[3:9],'|',row[9],'|',row[10],'| LtL',ltl,'|',row[-1])
