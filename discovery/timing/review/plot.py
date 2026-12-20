"""Figure for the historical test. Data are the individual ASAS-3 and Gaia rows."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE=Path(__file__).resolve().parent
D=HERE if (HERE/'tested.csv').exists() else HERE.parent/'historical'
INK='#142e43'
TEXT='#405567'
TEAL='#00726b'
AMBER='#a44e1a'
PALE='#d5dfe3'
plt.rcParams.update({'font.family':'DejaVu Sans','text.color':INK,'axes.labelcolor':TEXT,
 'xtick.color':TEXT,'ytick.color':TEXT,'axes.spines.top':False,'axes.spines.right':False,
 'axes.edgecolor':PALE,'axes.axisbelow':True,'axes.labelsize':10,'axes.titlesize':12,
 'xtick.labelsize':9,'ytick.labelsize':9,'pdf.fonttype':42})


def main():
    d=pd.read_csv(D/'tested.csv')
    rv=pd.read_csv(D/'velocity_residuals.csv')
    assert len(d)==783 and len(rv)==27
    fig=plt.figure(figsize=(10,9.3))
    label=fig.text
    label(.085,.955,"TIC 454543162     /     ARCHIVAL ECLIPSE TIMING",weight='bold',fontsize=11,color=TEAL)
    label(.085,.896,"The eclipse clock and velocities disagree",fontsize=22,weight='bold')
    label(.085,.852,"The original 6.1-year delay predicts when the old eclipses occurred. Gaia’s velocities",fontsize=12)
    label(.085,.827,"show little support for the accompanying motion of the binary.",fontsize=12)
    label(.085,.768,"01    Earlier eclipses",fontsize=13,weight='bold')
    label(.085,.738,"ASAS-3 in 2000–2009  ·  Each dot represents a 30-minute bin with at least five measurements.",fontsize=10,color=TEXT)
    off=np.logical_and.reduce([np.abs(d.btjd-d[k])*1440>110 for k in ('linear','circular','quadratic')])
    centered=d.MAG_0-d.field.map(d[off].groupby('field').MAG_0.median())
    for j,(key,title,col) in enumerate([('circular','Repeating delay',TEAL),('quadratic','Steady period change',AMBER)]):
        ax=fig.add_axes([.11+.458*j,.465,.37,.21])
        ax.axvspan(-30,30,facecolor=col,alpha=.07)
        ax.axhline(0,color='#a2b1ba',lw=.85)
        dt=(d.btjd-d[key])*1440
        for mid in np.arange(-180,181,30):
            values=centered[(dt>=mid-15)&(dt<mid+15)]
            if len(values)<5:
                continue
            q=np.percentile(values,[25,50,75])
            ax.vlines(mid,q[0],q[2],color=col,alpha=.52,lw=1.5)
            ax.plot(mid,q[1],'o',ms=5.2,color=col)
        ax.set(xlim=(-198,198),ylim=(.155,-.095),xticks=[-180,-90,0,90,180],
               yticks=[-.05,0,.05,.1,.15],xlabel="Minutes from the predicted center")
        ax.set_title(title,loc='left',color=col,pad=8,weight='bold')
        if not j:
            ax.set_ylabel('Change in V magnitude')
        ax.grid(axis='y',color=PALE,lw=.6)
    label(.11,.383,"Fainter stars plot lower. Bars show the middle half of each bin. Shading marks ±30 minutes.",fontsize=9.5,color=TEXT)
    label(.085,.328,"02    A separate velocity test",fontsize=13,weight='bold')
    ax=fig.add_axes([.11,.121,.48,.156])
    # Scale in units of the predicted signal. Bounds have delta chi-square 1.
    t=pd.read_csv(D/'velocity_test.csv')
    t=t[t.clock=='frozen'].reset_index(drop=True)
    ax.axvline(1,color=AMBER,lw=1.7,ls='--')
    ax.axvline(0,color=INK,lw=.85)
    for j,(i,txt) in enumerate(((0,'All 27 visits'),(1,'20 stricter visits'),(3,'+2 km/s noise'))):
        row=t.iloc[i]
        ax.plot([row.low,row.high],[2-j]*2,color=TEAL,lw=2)
        ax.plot(row.scale,2-j,'o',ms=6,color=TEAL)
        ax.text(-1.60,2-j,txt,va='center',size=9)
    ax.set(ylim=(-.65,2.7),xlim=(-1.65,1.26),xticks=[-.5,0,.5,1],yticks=[],xlabel='Fitted fraction of the predicted velocity signal')
    ax.spines['left'].set_visible(False)
    ax.text(1,2.55,'Predicted',size=9,color=AMBER,ha='center')
    label(.641,.256,"Gaia DR4 spectroscopy",weight='bold',fontsize=11)
    label(.641,.218,"The model predicts 2.55 km/s.",fontsize=10.3)
    label(.641,.191,"A scale of zero removes this signal.",fontsize=10.3)
    label(.641,.164,"Bars show a unit rise in χ² after",fontsize=10.3)
    label(.641,.137,"refitting the inner orbit. Other",fontsize=10.3)
    label(.641,.110,"periods remain possible.",fontsize=10.3)
    label(.085,.027,"ASAS-3  ·  NASA TESS  ·  ESA Gaia DR4      |      AI-assisted analysis for Julian      |      Unpublished",fontsize=9,color=TEXT)
    fig.savefig(HERE/'eclipse-test.png',dpi=155,facecolor='white')
    plt.close(fig)


if __name__=='__main__':
    main()
