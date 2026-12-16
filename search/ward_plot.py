"""Plot the DR2 positions from the direct membership comparison."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Circle
from priority_inputs import ROOT, FIELDS


def main():
    a = pd.read_csv(ROOT/'priority_ward2.csv')
    w = pd.read_csv(ROOT/'priority_ward_matches.csv')
    ra, dec = FIELDS['west'][:2]
    def offsets(t):
        return (t.ra-ra)*np.cos(np.deg2rad(dec))*60, (t.dec-dec)*60
    fig, axes = plt.subplots(1,2,figsize=(9,5.4))
    fig.subplots_adjust(left=.09,right=.98,top=.79,bottom=.19,wspace=.26)
    fig.text(.07,.92,'Cassiopeia 91779 and Ward association 2',fontsize=17,weight='bold')
    for i, ax in enumerate(axes):
        ax.set_axisbelow(True)
        ax.grid(color='#e3e9ef',lw=.65)
        ax.scatter(*offsets(a),color='#276589',s=14+12*i,alpha=.76,label='Ward et al. (2020) · 312')
        ax.scatter(*offsets(w),color='#cc4e21',s=22+15*i,edgecolor='white',lw=.45,label='Candidates · 22')
        ax.add_patch(Circle((0,0),8,fill=False,ec='#4f5663',ls='--',lw=1.25,label='8′ search radius'))
        ax.set_aspect('equal')
        ax.set_xlabel('East offset (arcmin)')
        ax.set_title(['Full association','Around the candidate centre'][i],loc='left',fontsize=11,weight='bold')
        ax.set_xlim((80,-80) if not i else (24,-24))
        ax.set_ylim((-22,138) if not i else (-20,28))
    axes[0].set_ylabel('North offset (arcmin)')
    c = w.iloc[[0]]
    m = a[a.source_id==c.nearest_ward2_dr2.iloc[0]]
    x,y = offsets(pd.concat([c,m]))
    axes[1].plot(x,y,color='#24354a',lw=1,zorder=0)
    axes[1].annotate('7.18′ nearest pair',(x.mean(),y.mean()),xytext=(-3,13),ha='left',
                     arrowprops={'arrowstyle':'-','color':'#596677'},fontsize=9)
    fig.legend(*axes[0].get_legend_handles_labels(),loc='lower center',ncol=3,frameon=False)
    fig.savefig(ROOT/'priority_ward.png',dpi=180)


if __name__ == '__main__':
    main()
