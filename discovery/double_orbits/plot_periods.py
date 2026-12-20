"""Generate a diagnostic plot for the two less catalogued outer-pair hypotheses."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator
from challenge import *
from pathlib import Path

def main():
    t=pd.read_csv(ROOT/'period_challenge.csv',dtype={'star':str})
    t=t[t.row.isin([12,28])].reset_index(drop=True)
    fig,axes=plt.subplots(2,2,figsize=(10.5,7.2))
    fig.subplots_adjust(top=.8,bottom=.17,left=.10,right=.96,wspace=.22,hspace=.50)
    fig.text(.04,.935,'Four clocks in two pairs of stars',fontsize=20,color='#19283d',weight='bold')
    fig.text(.04,.875,'Each panel folds one star’s measured velocities on its own period. The two rows show separate pairs.',fontsize=11,color='#42536a')
    for j,x in enumerate(t.itertuples()):
        a=axes.flat[j]
        v=pd.read_csv(ROOT/f'epochs/p{x.row:02d}.csv',dtype={'source_id':str})
        v=v[(v.source_id==x.star)&uses(v)]
        p=x.new_period
        time=v.obs_time_rv.to_numpy()
        y=v.radial_velocity.to_numpy()-x.gamma
        dy=v.radial_velocity_error.to_numpy()
        phase=(time-np.min(time))/p%1
        phi=np.linspace(0,1,250)
        beta=linear(design(phase,1),y,dy)[0]
        a.axhline(0,color='#b5c0c9',lw=.75)
        a.plot(phi,design(phi,1)@beta,lw=2,c='#213349',zorder=2)
        accent=['#037c79','#94552c'][j//2]
        a.errorbar(phase,y,dy,fmt='o',ms=5,mec='white',mew=.65,color=accent,alpha=.9,elinewidth=1,zorder=3)
        a.set_xlim(0,1)
        a.set_xticks([0,.25,.5,.75,1])
        a.yaxis.set_major_locator(MaxNLocator(nbins=5))
        a.tick_params(colors='#42536a',labelsize=9,length=3)
        a.set_title(f'Pair {x.row}   ·   Star {["A","B"][j%2]}     {p:.5f} days     {len(y)} visits',loc='left',fontsize=11,color=accent,weight='bold')
        for sp in ['top','right']:
            a.spines[sp].set_visible(False)
        for sp in ['left','bottom']:
            a.spines[sp].set_color('#d6dce4')
        if j>1:a.set_xlabel('Orbital phase',color='#42536a')
        if j%2==0:a.set_ylabel('Relative velocity (km/s)',fontsize=10,color='#42536a')
    fig.text(.04,.056,'Gaia DR4 epoch spectroscopy. Each star has its own phase zero, velocity offset and vertical scale.',color='#42536a',fontsize=9)
    fig.text(.04,.028,'The curves include two harmonics. These measurements alone cannot show that either wide pair is gravitationally bound.',color='#42536a',fontsize=9)
    fig.savefig(ROOT/'four-clocks.png',dpi=132)
    plt.close(fig)
if __name__=='__main__':
    main()
