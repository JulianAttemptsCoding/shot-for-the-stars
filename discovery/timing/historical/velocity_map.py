"""Audit the velocity discrepancy with an eccentric inner orbit. Exploratory scan."""
import numpy as np
import pandas as pd
from scipy.optimize import least_squares
from velocity import HERE,clocks,outer,t,err,vel,strict

# Optimize orbital phase, period, eccentricity vector, amplitude and mean velocity.
def kepler(clock,keep,shift=True):
    tau,dv=outer(clock,t[keep])
    # Recenter and rescale the time coordinate for long-period trials.
    # A free orbital phase and period absorb this affine transform exactly.
    raw=t[keep]-1000.
    slope,intercept=np.polyfit(raw,tau,1)
    day=(raw-tau+intercept)/(1-slope) if shift else raw
    data=vel[keep]-dv+dv.mean()
    sigma=err[keep]
    angle=day*2*np.pi/2.4867
    a,b,g=np.linalg.lstsq(np.stack([np.cos(angle),np.sin(angle),np.ones(len(day))],axis=1),
                         data,rcond=None)[0]
    initial=[np.arctan2(-b,a),0.,.001,.001,np.hypot(a,b),g]
    def residual(p):
        phi,offset,h,k,amp,mean=p
        w=np.arctan2(k,h)
        e=np.hypot(h,k)
        M=phi+day*(2*np.pi/(2.4867+offset*1.e-4))-w
        E=M
        for _ in range(5):
            E=E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
        f=np.arctan2(np.sqrt(1-e*e)*np.sin(E),np.cos(E)-e)
        return (mean+amp*(np.cos(f+w)+h)-data)/sigma
    limit=np.array([10,6,.3,.3,150,150])
    fit=least_squares(residual,initial,bounds=(-limit,limit),x_scale='jac',max_nfev=60)
    assert fit.success and np.all(abs(fit.x)<limit*.999),(clock,fit.x,fit.message)
    return float(fit.fun@fit.fun)


def main():
    allpts=np.ones(len(t),bool)
    null=kepler((1.,0.,0.),allpts)
    for clean in [allpts,strict]:
        print(int(clean.sum()),"null / predicted / no phase correction",
              [round(v,3) for v in (kepler((1.,0.,0.),clean),kepler(clocks['frozen'],clean),
                                    kepler(clocks['frozen'],clean,False))])
    for key in clocks:
        print(key,round(kepler(clocks[key],allpts),3))
    # Only test competitive timing curves. A nonnegative RV cost bounds the
    # maximum gain over the null by its entire chi-square.
    scan=pd.read_csv(HERE/'recheck.csv')
    out=[]
    for label,table in scan.groupby("test"):
        circ=table[table.model=='circular'].copy()
        limit=circ.loss.min()+null+20
        cand=circ[circ.loss<limit].copy()
        cand['rv_score']=[kepler((r.setting,r.c2/1440,r.c3/1440),allpts) for r in cand.itertuples()]
        cand['total']=cand.loss+cand.rv_score-null
        best=cand.loc[cand.total.idxmin()]
        jump=table[table.model=='jump'].loss.min()
        # Even zero velocity residual would not rescue an omitted period.
        assert best.total<limit-null
        print(label,len(cand),"best assessed P, combined score, jump comparison",
              round(best.setting),round(best.total,2),round(jump,2))
        out.append(cand)
    pd.concat(out).to_csv(HERE/'timing_velocity_grid.csv',index=False)


if __name__=='__main__':
    main()
