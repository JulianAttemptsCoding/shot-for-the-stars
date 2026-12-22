"""How robust is CTOI 290048573's dip at phase 0.5? Depth against baseline length and core width, each with 36 off-eclipse phases as the null."""
import pickle,numpy as np,sys,itertools
P,T0=1.483388,938.0130; R={k:pickle.load(open(f'.moonshot-local/jd_{k}.pkl','rb')) for k in ('SPOC','QLP')}
def dep(k,c,bl,core,mask,secs=None):
    o=[]
    for s,t,f in R[k]:
        if secs and s not in secs: continue
        n=np.round((t-T0)/P-c); x=(t-T0-(n+c)*P)*24
        for j in np.unique(n[abs(x)<core]):
            e=n==j; b=e&(abs(x)>mask)&(abs(x)<bl); i=e&(abs(x)<core)
            if i.sum()<2 or (b&(x<0)).sum()<3 or (b&(x>0)).sum()<3: continue
            q=np.polyfit(x[b],f[b],2); o.append(1e6*(1-(f[i]/np.polyval(q,x[i])).mean()))
    o=np.array(o); return len(o),o.mean(),o.std(ddof=1)/len(o)**.5,np.median(o)
ph=[c for c in np.arange(0,1,.02) if min(c,1-c)>.06 and abs(c-.5)>.06]
for k,(core,mask),bl in itertools.product(('SPOC','QLP'),((.2,.32),(.316,.45)),(1.4,1.95,2.5)):
    a=dep(k,.5,bl,core,mask); g=np.array([dep(k,c,bl,core,mask)[1] for c in ph]); print(k,'core %.2f h baseline %.2f h | phase .5: n %d mean %.0f +- %.0f median %.0f'%(core,bl,*a),'| null mean %.0f sd %.0f max %.0f -> %.1f null-sd'%(g.mean(),g.std(),g.max(),(a[1]-g.mean())/g.std()),'| dip %.0f'%dep(k,0,bl,core,mask)[1])
for k in R: print(k,'by sector (core .2, bl 1.95):',[(s,)+tuple(int(v) for v in dep(k,.5,1.95,.2,.32,[s])[:3]) for s,_,_ in R[k]])
