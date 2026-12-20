"""Fixed-clock tests, eclipse timings and TESS difference images for TIC 463549712."""
import numpy as np
import pandas as pd
from astropy.timeseries import BoxLeastSquares
from scipy.optimize import least_squares
from pixels import ROOT, ID, RA, DEC, SECTORS, pixels

P = 1.606890580913759
R = 9.477324194921675
T = 1544.7279253054232  # sector 9 coarse BLS epoch, BTJD


def offset(t,epoch,period):
    return (t-epoch+period/2)%period-period/2


def centroid(delta,x,y):
    yy,xx=np.indices(delta.shape)
    use=np.hypot(xx-x,yy-y)<2.6
    return np.array([np.average(a[use],weights=delta[use]) for a in (xx,yy)])


def amplitude(t,z):
    phase=2*np.pi*(t-T)/R
    X=np.column_stack([np.ones(len(t)),t-t.mean(),np.cos(phase),np.sin(phase)])
    a,b=np.linalg.lstsq(X,z,rcond=None)[0][-2:]
    return np.hypot(a,b),np.arctan2(b,a)/(2*np.pi)%1


def sector(n):
    t,f,bg,w=pixels(n)
    x,y=map(float,w.world_to_pixel_values(RA,DEC))
    yy,xx=np.indices(f.shape[1:])
    r=np.hypot(xx-x,yy-y)
    c=f[:,r<1].sum(axis=1)
    out=np.abs(offset(t,T,P/2))>.14
    z=c/np.median(c[out])-1
    keep=out & (abs(z-np.median(z[out]))<5*np.std(z[out]))
    amp,phase=amplitude(t[keep],z[keep])
    # Check injection recovery on precisely the same sampling window.
    test=amplitude(t[keep],z[keep]+.02*np.cos(2*np.pi*(t[keep]-T)/R))[0]
    assert abs(test-.02)<=amp+1e-8
    bls=BoxLeastSquares(t,z)
    durations=[.06,.1,.16,.22]
    grid=np.linspace(.65,10,6500)
    scan=bls.power(grid,durations)
    k=np.argmax(scan.power)
    fixed=bls.power(np.array([P/2,P,2*P,R/12,R/6,R/3,R/2,R,2*R]),durations)
    assert np.isclose(fixed.period[1],P)
    result=dict(sector=n,N=len(t),blind=grid[k],amp_R=amp,phase_R=phase,injected=test)
    result.update(dict(zip('half P double sixth_half sixth sixth_double R_half R R_double'.split(),
                           fixed.power/fixed.power[1])))
    centers=[]
    for label,h in [('primary',0),('secondary',.5)]:
        dt=offset(t,T+h*P,P)
        near=abs(dt)<.119
        def residual(p):
            mid,depth,width,index,base=p
            return base-depth*np.exp(-abs((dt[near]-mid)/width)**index)-z[near]
        fit=least_squares(residual,[0,.3 if not h else .09,.05,2,0],
                          bounds=([-.05,0,.02,1,-.05],[.05,.6,.1,5,.05]),loss='soft_l1',f_scale=.006)
        assert fit.success
        mid=fit.x[0]
        cycle=np.mean(np.rint((t[near]-T)/P-h))+h
        centers.append((n,label,cycle,mid))
        inside=abs(dt-mid)<.014
        outside=(abs(dt-mid)>.135)&(abs(dt-mid)<.23)
        image=np.median(f[outside],axis=0)-np.median(f[inside],axis=0)
        pos=centroid(image,x,y)
        sky=w.pixel_to_world_values(*pos)
        east,north=(sky[0]-RA)*np.cos(np.radians(DEC))*3600,(sky[1]-DEC)*3600
        result[label+'_east']=east
        result[label+'_north']=north
        result[label+'_depth']=np.median(z[outside])-np.median(z[inside])
        # Translate the actual difference image, checking the centroid scale.
        shifted=np.roll(image,1,axis=1)
        np.testing.assert_allclose(centroid(shifted,x+1,y),pos+[1,0],atol=1e-7)
        np.savetxt(ROOT/f'{label}_{n}.csv',image,delimiter=',',fmt='%.7g')
    pd.DataFrame(dict(btjd=t,relative=z,background=bg)).to_csv(
        ROOT/f'sector{n}.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    return result,centers


def main():
    tic=pd.read_csv(ROOT/'tic.csv',dtype=str)
    nearest=tic.iloc[tic.dstArcSec.astype(float).argmin()]
    assert nearest.GAIA==ID and nearest.ID=='463549712' and float(nearest.dstArcSec)<.4
    results,times=[],[]
    for n in (*SECTORS,63,90):
        row,centers=sector(n)
        results.append(row)
        times.extend(centers)
    data=pd.DataFrame(results)
    data.to_csv(ROOT/'summary.csv',index=False)
    print(data[['sector','blind','half','double','sixth','R','primary_depth','secondary_depth','amp_R','phase_R']].round(5).to_string(index=False))
    for label in ['primary','secondary']:
        print(label,'offsets arcsec',np.hypot(data[label+'_east'],data[label+'_north']).round(2).tolist())
    timings=pd.DataFrame(times,columns=['sector','type','cycle','offset_days'])
    for label,g in timings.groupby('type'):
        train=g[g.sector.isin(SECTORS)]
        slope,base=np.polyfit(train.cycle,train.offset_days,1)
        errors=(g.offset_days-base-slope*g.cycle)*1440
        timings.loc[g.index,'prediction_error_min']=errors
        full=np.polyfit(g.cycle,g.offset_days,1)[0]+P
        print(label,'first four epoch and period',T+base,P+slope,'all',full,'prediction residual min',errors.round(2).tolist())
    timings.to_csv(ROOT/'timings.csv',index=False)


if __name__=='__main__':
    main()
