"""Plot every eclipse window that fit_joint.py uses. usage: look_events.py <light-curve folder> out.png tic [tic ...]"""
import sys,numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, fit_joint as F
D=sys.argv[1]; T=[int(x) for x in sys.argv[3:]]; L=pd.read_csv(D+'/products.csv'); fig,ax=plt.subplots(len(T),4,figsize=(13,2.5*len(T)),squeeze=False)
for a,tic in zip(ax,T):
    g,T0,P=F.ST[tic]; ts,q=F.lc(D,L,tic,'TESS-SPOC','SAP'),F.lc(D,L,tic,'QLP','SAP')
    for b,r in zip(a,F.build([ts,q],T0,P,0.,1.2)): b.plot(r[2]-r[6],r[3],'.',ms=2); y=r[3]; b.set_ylim(np.percentile(y,.5)-.004,np.percentile(y,99.5)+.004); b.set_title(f'{tic} S{r[0]} n={r[1]} exp {r[4]*1440:.0f} min',fontsize=8); b.axvline(0,color='r',lw=.5)
fig.tight_layout(); fig.savefig(sys.argv[2],dpi=70)
