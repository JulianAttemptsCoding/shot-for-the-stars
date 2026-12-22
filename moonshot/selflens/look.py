"""Plot every covered predicted crossing of the listed stars (flux/linear baseline, 1-h bins), with the best shift marked."""
import sys,numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
T=pd.read_csv('moonshot/selflens/targets.csv').set_index('source_id'); R=pd.read_csv(sys.argv[2]).set_index('source_id'); I=[int(x) for x in sys.argv[1].split(',')]; fig,ax=plt.subplots(len(I),8,figsize=(22,2.6*len(I)),squeeze=False)
for row,g in zip(ax,I):
    z=np.load(f'.moonshot-local/sl_tess/{g}.npz'); t,f,s=z['t'],z['f'],z['sec']; r,q=T.loc[g],R.loc[g]; W=r.T14_h/24; n0=round((np.median(t)-r.Tfront)/r.period); k=0; print(g,'P %.3f+-%.4f e %.3f T14 %.1f h M1 %.2f R1 %.2f sig %.0f %s'%(r.period,r.period_error,r.eccentricity,r.T14_h,r.mass_flame,r.radius_flame,r.significance,r.solution_type))
    for n in range(int((t.min()-r.Tfront)/r.period)-1,int((t.max()-r.Tfront)/r.period)+2):
        tc=r.Tfront+n*r.period+(n-n0)*q.dP*r.period_error+q['shift']; m=abs(t-tc)<max(5*W,3)
        if m.sum()<60 or (abs(t-tc)<W).sum()<8 or k>7: continue
        x=t[m]-tc; y=f[m]; b=np.round(x*24).astype(int); u=np.unique(b); a=row[k]; a.plot(u/24,[1e6*(np.mean(y[b==i])-np.median(y)) for i in u],'.',ms=3); a.axvspan(-W/2,W/2,color='#dddddd'); a.set_title(f'{str(g)[:7]} S{s[m][0]} {tc:.2f}',fontsize=8); lo,hi=np.percentile([1e6*(np.mean(y[b==i])-np.median(y)) for i in u],[2,99.5]); a.set_ylim(1.4*min(lo,-300),1.3*max(hi,300)); k+=1
fig.tight_layout(); fig.savefig(sys.argv[3],dpi=60)
