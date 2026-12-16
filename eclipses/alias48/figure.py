"""Create an overview and compute approximate observing times at the geocentre."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.time import Time
from astropy.coordinates import get_body_barycentric
from measure import ROOT,TARGET,fit,predict,save


def calendar(coef):
    k = np.arange(441,456)
    times = coef[0]+k*coef[1]/2+(k%2)*coef[2]+2457000
    earth = times.copy()
    for _ in range(3):
        t = Time(earth,format='jd',scale='tdb')
        earth = times-(TARGET.cartesian.xyz.value@get_body_barycentric('earth',t).xyz.value)*499.004784/86400
    utc = Time(earth,format='jd',scale='tdb').utc
    dates = pd.DataFrame(dict(k=k,event=np.where(k%2,'deeper','shallower'),
                              bjd_tdb=times,geocentric_utc=utc.iso))
    save(dates,'predictions.csv')
    print(dates.head(4))


def plot():
    d = pd.read_csv(ROOT/'flux.csv')
    e = pd.read_csv(ROOT/'eclipses.csv')
    ir = pd.read_csv(ROOT/'infrared.csv')
    c = fit(e)
    calendar(c)
    dark,teal,orange = '#142D47','#007875','#BD4427'
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':dark,
                         'axes.labelcolor':dark,'xtick.color':dark,'ytick.color':dark,
                         'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#b2c3cd'})
    fig = plt.figure(figsize=(11,8.4),facecolor='#fafbfc')
    fig.text(.075,.945,'TIC 170081245     /     JULIAN     /     RESEARCH NOTE     •     DEC 2026',size=10,weight='bold',color=teal)
    fig.text(.074,.884,'48 orbits in one Gaia eclipse cycle',size=26,weight='bold')
    fig.text(.075,.84,'TESS measures a 13.14011-day orbit. Gaia’s eclipse model repeats every 630.76 days.',size=13)
    a = fig.add_axes([.09,.536,.87,.22])
    b = fig.add_axes([.09,.145,.38,.235])
    z = fig.add_axes([.58,.145,.38,.235])
    for ax in [a,b,z]:
        ax.set_axisbelow(True)
        ax.grid(axis='y',color='#e2e8ee')
        ax.set_facecolor('#fafbfc')
    a.set_title('Four eclipses in 25 days   /   TESS sector 34',loc='left',weight='bold',pad=10)
    q = d[d.sector==34]
    origin = q.t.min()
    a.scatter(q.t-origin,q.main,s=1,color=dark)
    for r in e[e.sector==34].itertuples():
        x = r.mid-origin
        color = orange if r.deep else teal
        a.scatter((q.t-origin)[abs(q.t-r.mid)<.13],q.main[abs(q.t-r.mid)<.13],s=7,color=color)
        a.text(x+.40,.69 if r.deep else .76,'Deeper' if r.deep else 'Shallower',color=color,weight='bold')
    a.set(xlim=(-.3,25.7),ylim=(.41,1.075),ylabel='Relative flux',xlabel='Days since start of observations')
    b.set_title('All 17 TESS eclipses',loc='left',weight='bold',pad=10)
    for r in e.itertuples():
        sub=d[abs(d.t-r.mid)<.16]
        b.scatter((sub.t-r.mid)*24,sub.main,s=2,alpha=.26,color=orange if r.deep else teal,rasterized=True)
    b.set(xlim=(-3.6,3.6),ylim=(.4,1.1),xlabel='Hours from measured centre',ylabel='Relative flux')
    z.set_title('Infrared check   /   NEOWISE',loc='left',weight='bold',pad=10)
    q = ir[abs(ir.hours)<7]
    z.axvspan(-1.5,1.5,color='#dbe8ee')
    for label,col,marker in [('W1',teal,'o'),('W2',orange,'x')]:
        z.scatter(q.hours,q[label.lower()],label=label,s=25,c=col,marker=marker)
    z.set(xlim=(-7,7),ylim=(.66,-.1),ylabel='Dimming (magnitudes)',xlabel='Hours from predicted centre')
    z.legend(loc='lower right',frameon=False)
    fig.text(.075,.033,'ESA Gaia / DPAC   •   NASA TESS / MAST   •   NEOWISE / IRSA     |     AI-assisted draft for review',size=9)
    fig.savefig(ROOT/'alias48.png',dpi=180)
    plt.close(fig)


if __name__=='__main__':
    plot()
