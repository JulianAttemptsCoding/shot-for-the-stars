"""Small-multiple colour-magnitude diagrams: each pair against a reference main sequence."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
R=pd.read_csv('pairs.csv')
plt.rcParams.update({'font.family':'Times New Roman','font.size':9})
# reference main sequence (Pecaut & Mamajek 2013 table, Gaia G and BP-RP), no extinction
ms=np.array([[-0.09,0.5],[0.15,1.6],[0.38,2.5],[0.58,3.5],[0.82,4.7],[0.98,5.5],[1.22,6.6],[1.5,7.7],[1.84,8.8],[2.2,9.8],[2.6,10.9],[3.0,11.9]])
fig,axs=plt.subplots(2,3,figsize=(6.5,4.3),sharex=True,sharey=True)
for ax,r in zip(axs.flat,R.itertuples()):
    dm=5*np.log10(r.dist_pc/10)
    ax.plot(ms[:,0],ms[:,1],color='#9c9c9c',lw=1,ls='--',zorder=0)
    ax.plot([r.bprp_A,r.bprp_B],[r.G_A-dm,r.G_B-dm],color='#9c9c9c',lw=.8,zorder=1)
    ax.scatter(r.bprp_A,r.G_A-dm,s=40,color='#257de0',edgecolor='white',lw=.8,zorder=3)
    ax.scatter(r.bprp_B,r.G_B-dm,s=40,facecolor='white',edgecolor='#257de0',lw=1.3,zorder=3)
    ax.text(r.bprp_A+.12,r.G_A-dm,'A',va='center',fontsize=8); ax.text(r.bprp_B+.12,r.G_B-dm,'B',va='center',fontsize=8)
    ax.set_title(f'WDS {r.wds}',fontsize=9)
    for s in ('top','right'): ax.spines[s].set_visible(False)
axs[0,0].invert_yaxis(); axs[0,0].set_xlim(-0.2,2.6); axs[0,0].set_ylim(11,0)
for ax in axs[1]: ax.set_xlabel('$G_{BP}-G_{RP}$')
for ax in axs[:,0]: ax.set_ylabel('$M_G$')
fig.tight_layout(); fig.savefig('cmd.png',dpi=300)
