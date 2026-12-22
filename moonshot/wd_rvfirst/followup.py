"""Robust single-star follow-up. usage: followup.py targets.csv cache sid [split_BTJD]
1-h binned, glitch-cut data; linear ephemeris (P within +-6 sigma of Gaia) fitted on data after split_BTJD, then tested on data before it, then on all."""
import sys, numpy as np, pandas as pd
S=int(sys.argv[3]); r=pd.read_csv(sys.argv[1]).set_index('source_id').loc[S]; split=float(sys.argv[4]) if len(sys.argv)>4 else 0
P=r.period; e=r.eccentricity; f=np.radians(90-r.arg_periastron); E=2*np.arctan(np.sqrt((1-e)/(1+e))*np.tan(f/2)); Tb=2457936.875+r.t_periastron+((E-e*np.sin(E))%(2*np.pi))/2/np.pi*P+P/2-2457000
w=P/np.pi/(215.03*((r.mass_flame+r.m2min)*(P/365.25)**2)**(1/3)/r.radius_flame)
t,F=np.load(f'{sys.argv[2]}/{S}.npy'); o=np.isfinite(F)&(abs(F-1)<.02); t,F=t[o],F[o]
b=np.floor(t*48).astype(int); u,k,n=np.unique(b,return_inverse=True,return_counts=True); T=np.bincount(k,t)/n; Y=np.bincount(k,F)/n; g=n>=2; T,Y=T[g],1e6*(1-Y[g])
sec=np.floor(T/13.6); sd=pd.Series(Y).groupby(sec).transform(lambda x:1.4826*np.median(abs(x-np.median(x)))).values; W=1/np.maximum(sd,50)**2; Y=np.clip(Y,-6*sd,None)
def fit(m,Ps,xs):
    best=(-9,)
    for p in Ps:
        y=((T[m]-Tb)/p+.5)%1-.5; y=y*p
        for x0 in xs:
            q=abs(y-x0)<w/2; s=W[m][q].sum()
            if q.sum()>8:
                d=(Y[m][q]*W[m][q]).sum()/s; z=d*s**.5
                if z>best[0]: best=(z,p,x0,d)
    return best
def events(p,x0):
    ev=np.round((T-Tb-x0)/p); x=T-Tb-x0-ev*p; out=[]
    for j in np.unique(ev):
        a=ev==j; q=a&(abs(x)<w/2); c=a&(abs(x)>.7*w)&(abs(x)<2.5*w)
        if q.sum()>=3 and c.sum()>=5: out.append((j,Tb+x0+j*p,np.median(Y[c])*-1+Y[q].mean()))
    return np.array(out),x
def show(lab,d):
    if len(d)<3: print(lab,'n',len(d)); return
    print(f'{lab}: n {len(d)} mean {d.mean():.0f} +- {d.std(ddof=1)/len(d)**.5:.0f} median {np.median(d):.0f} | >0: {(d>0).mean():.0%} | without largest {np.sort(d)[:-1].mean():.0f}')
Ps=P+np.linspace(-6,6,121)*r.period_error; xs=np.arange(-.08*P,.08*P,.02)
late=T>split; z,p,x0,d=fit(late,Ps,xs); print(f'T14 {w*24:.1f} h | fit on BTJD>{split:.0f}: P {p:.5f} (Gaia {P:.5f}+-{r.period_error:.5f}) offset {x0*24:+.1f} h, depth {d:.0f} z(white) {z:.1f}')
if split:
    # held-out: scan only P values that keep the late phase fixed at its mean epoch
    t0=np.mean([a[1] for a in events(p,x0)[0] if a[1]>split]); m=~late; res=[]
    for q in P+np.linspace(-6,6,241)*r.period_error:
        y=((T[m]-t0)/q+.5)%1-.5; i=abs(y*q)<w/2; s=W[m][i].sum()
        if i.sum()>8: res.append(((Y[m][i]*W[m][i]).sum()/s**.5,q))
    null=[]
    for off in np.arange(.12,.88,.02):
        null.append(max(((Y[m][i]*W[m][i]).sum()/W[m][i].sum()**.5) for q in P+np.linspace(-6,6,241)*r.period_error for i in [abs((((T[m]-t0)/q-off+.5)%1-.5)*q)<w/2] if i.sum()>8))
    zz,q=max(res); print(f'HELD-OUT early data: best z {zz:.1f} at P {q:.5f} | same scan at {len(null)} other phases: median {np.median(null):.1f} max {max(null):.1f}, fraction >= {np.mean(np.array(null)>=zz):.2f}'); Ps=q+np.linspace(-.3,.3,61)*r.period_error
z,p,x0,d=fit(T>0,Ps,xs); ev,x=events(p,x0); print(f'ALL: P {p:.5f} T0 BTJD {Tb+x0:.4f} (offset {x0*24:+.1f} h) depth {d:.0f}'); show('events',ev[:,2]); show('  even',ev[ev[:,0]%2==0,2]); show('  odd',ev[ev[:,0]%2==1,2])
print('events:',[(int(a[1]),int(a[2])) for a in ev])
print('profile h:ppm',[(h,int(np.average(Y[abs(x*24-h)<.5],weights=W[abs(x*24-h)<.5]))) for h in range(-9,10)])
g=np.arange(0,1,.01); v=np.array([np.average(Y[i],weights=W[i]) for a in g for i in [abs((((T-Tb-x0)/p-a+.5)%1-.5)*p)<w/2]]); s=1.4826*np.median(abs(v-np.median(v))); print(f'phase scan: dip {v[0]:.0f}, scatter {s:.0f}, next deepest {np.sort(v[4:96])[-1]:.0f} at {g[4:96][v[4:96].argmax()]:.2f}; companion-in-front (0.5) {v[50]:.0f}, window max {v[44:57].max():.0f}')
