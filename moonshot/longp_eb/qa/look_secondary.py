"""Every window at the phase of the secondary eclipse. usage: look_secondary.py <lc folder> out.png tic offset_days"""
import sys,os,numpy as np,pandas as pd,matplotlib; os.environ['MAXEV']='99'; matplotlib.use('Agg'); import matplotlib.pyplot as plt, fit_joint as F
D,out,tic,off=sys.argv[1],sys.argv[2],int(sys.argv[3]),float(sys.argv[4]); L=pd.read_csv(D+'/products.csv'); r=pd.read_csv(F.LOC+f'/fit_{tic}.csv').iloc[0]; F.flat=lambda *a:True
W=[(p,x) for p,q in (('SPOC',F.lc(D,L,tic,'TESS-SPOC','SAP')),('QLP',F.lc(D,L,tic,'QLP','SAP')),('PDC',F.lc(D,L,tic,'TESS-SPOC','PDC'))) for x in F.build([q],r.T0,r.P,off,.6,need=5)]; W.sort(key=lambda a:(a[1][0],a[0]))
n=len(W); fig,ax=plt.subplots(-(-n//5),5,figsize=(14,2.1*-(-n//5)),squeeze=False)
for a,(p,x) in zip(ax.flat,W):
    d=(x[2]-x[6])*24; i=np.abs(d)<1.3; j=(np.abs(d)>4)&(np.abs(d)<10); c=np.polyfit(d[j],x[3][j],1) if j.sum()>6 else [0,1]; y=x[3]/np.polyval(c,d); e=np.std(y[j]); a.plot(d,1e3*(y-1),'.',ms=3); a.set_ylim(-14,8); a.axvline(0,color='r',lw=.5); a.set_title(f'S{x[0]} {p} depth {1e6*(1-y[i].mean()):.0f} +- {1e6*e/i.sum()**.5:.0f} ppm' if i.any() else f'S{x[0]} {p} gap',fontsize=8); print(x[0],p,a.get_title())
fig.tight_layout(); fig.savefig(out,dpi=60)
