"""Three-panel figure: target O-C with Gaia check, control binary, Gaia 2017 eclipse points."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.optimize import least_squares
import timing
B,O,A='#257de0','#f47230','#00b894'; INK,MUTED='#191919','#666666'
plt.rcParams.update({'font.size':10,'axes.edgecolor':MUTED,'axes.labelcolor':INK,'xtick.color':MUTED,'ytick.color':MUTED})
yr=lambda btjd:2000+(btjd+2457000-2451544.5)/365.25
T=pd.read_csv('primary_times.csv').query("source=='cut'")
n,t,e=T.cycle.values,T.t.values,T.err.values; w=1/e
lin=np.linalg.lstsq(np.vstack([np.ones_like(n),n]).T*w[:,None],t*w,rcond=None)[0]
q=np.linalg.lstsq(np.vstack([np.ones_like(n),n,n**2]).T*w[:,None],t*w,rcond=None)[0]
oc=(t-lin[0]-lin[1]*n)*1440
G=pd.read_csv('gaia_offsets.csv'); S=pd.read_csv('season_offsets.csv').query("source=='cut'")
fig,ax=plt.subplots(1,3,figsize=(14,4.4),gridspec_kw=dict(width_ratios=[1.6,1,1]))
a=ax[0]
nn=np.linspace(-700,620,400); a.plot(yr(lin[0]+lin[1]*nn),(q[0]+q[1]*nn+q[2]*nn**2-lin[0]-lin[1]*nn)*1440,color=MUTED,lw=2,ls='--',
       label='Quadratic fitted to TESS only (extrapolated)',zorder=1)
a.errorbar(yr(t),oc,e*1440,fmt='o',ms=4,color=B,ecolor=B,elinewidth=1,label='TESS primary minima (63)',zorder=3)
seas_t={'A':1630,'B':2338,'C':3067}
for i,r in enumerate(S.query("kind=='secondary'").itertuples()):
    shift=S.query("kind=='secondary'").offset_min.mean()-S.query("kind=='primary'").offset_min.mean()
    a.errorbar(yr(seas_t[r.season])+.12,r.offset_min-shift,r.err_min,fmt='D',ms=6,mfc='white',color=A,elinewidth=1.5,
               label='TESS secondary eclipses, season stack' if i==0 else None,zorder=4)
for r in G.itertuples():
    if r.edge: a.annotate('',xy=(yr(r.btjd),r.lo_min+14),xytext=(yr(r.btjd),r.lo_min),arrowprops=dict(arrowstyle='->',color=O,lw=2))
    else: a.errorbar(yr(r.btjd),r.offset_min,[[r.offset_min-r.lo_min],[r.hi_min-r.offset_min]],fmt='s',ms=7,color=O,elinewidth=2,
                     label='Gaia DR4 epoch photometry' if r.season=='2017' else None,zorder=5)
a.text(yr(G.btjd[0])+.1,G.lo_min[0]+2,'Gaia 2015\nlower limit',color=INK,fontsize=8.5)
a.axhline(0,color=MUTED,lw=.8)
a.set_xlabel('Year'); a.set_ylabel('Eclipse delay vs constant TESS period (min)')
a.set_title('TIC 454543162: eclipses drift from a constant period',loc='left',fontsize=11,color=INK,weight='bold')
a.legend(frameon=False,fontsize=8.3,loc='upper right'); a.set_ylim(-6,40)
b=ax[1]; C=pd.read_csv('control_times.csv').query("star=='ctl1'")
cn,ct,ce=C.cycle.values,C.t.values,C.err.values; cw=1/ce
cl=np.linalg.lstsq(np.vstack([np.ones_like(cn),cn]).T*cw[:,None],ct*cw,rcond=None)[0]
b.errorbar(yr(ct),(ct-cl[0]-cl[1]*cn)*1440,ce*1440,fmt='o',ms=4,color=B,elinewidth=1)
b.axhline(0,color=MUTED,lw=.8); b.set_ylim(-6,6); b.set_xlabel('Year'); b.set_ylabel('Residual (min)')
b.set_title('Control binary, same TESS sectors',loc='left',fontsize=11,color=INK,weight='bold')
b.text(.03,.05,'Gaia DR4 5234338972201852160, 1.85° away\nseason means within 0.1 min',transform=b.transAxes,fontsize=8.5,color=INK)
c=ax[2]
d=pd.read_csv('gaia_epoch.csv'); d=d[np.isfinite(d.g_flux)]
tcb=d.g_obs_time.values+2455197.5; tg=tcb-1.550519768e-8*(tcb-2443144.5003725)-2457000
_,tpl=timing.run('cut'); cyc=np.round((tg-lin[0])/lin[1]); x=(tg-lin[0]-lin[1]*cyc)
ph=((tg-lin[0])/lin[1])%1; F0=np.median(d.g_flux.values[(abs(ph-.5)>.06)&(ph>.06)&(ph<.94)]); f=d.g_flux.values/F0
m=(tg>700)&(tg<900)&(abs(x)<.15)
xx=np.linspace(-.15,.15,300); dq=(q[0]+q[1]*cyc[m].mean()+q[2]*cyc[m].mean()**2-lin[0]-lin[1]*cyc[m].mean())
c.plot(xx*24,1-1.05*(1-tpl(abs(xx))),color=MUTED,lw=2,ls='--',label='Constant-period prediction')
c.plot(xx*24,1-1.05*(1-tpl(abs(xx-dq))),color=B,lw=2,label='TESS quadratic prediction (+%.0f min)'%(dq*1440))
c.plot(x[m]*24,f[m],'s',ms=8,color=O,mec='white',mew=1.5,label='Gaia G, 2017 (BTJD 781-881)',zorder=5)
c.set_xlabel('Hours from constant-period minimum'); c.set_ylabel('Relative G flux'); c.set_ylim(.905,1.012)
c.set_title('Gaia 2017 eclipse, independent check',loc='left',fontsize=11,color=INK,weight='bold')
c.legend(frameon=False,fontsize=8,loc='lower left')
for z in ax: z.spines[['top','right']].set_visible(False); z.grid(axis='y',alpha=.15)
fig.tight_layout(); fig.savefig('third-body.png',dpi=150)
