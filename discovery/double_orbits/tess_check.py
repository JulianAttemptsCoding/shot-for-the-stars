"""Fixed-frequency TESS image test for Gaia periods and first harmonics."""
import os
for k in ['OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS']: os.environ[k]='1'
import io,zipfile,warnings
import numpy as np,pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from photometry_data import HERE,ASSETS,sectors
warnings.filterwarnings('ignore',module='astropy.wcs')
def inputs(row,sector):
    with zipfile.ZipFile(ASSETS/f'row{row.row:02d}_{sector}.zip') as z:
        with fits.open(io.BytesIO(z.read(next(n for n in z.namelist() if n.endswith('.fits'))))) as f:
            positions=WCS(f[2].header).all_world2pix([[row.ra1,row.dec1],[row.ra2,row.dec2]],0)
            d=f[1].data
            keep=(d['QUALITY']==0)&np.isfinite(d['TIME'])
            t=d['TIME'][keep]
            flux=d['FLUX'][keep].astype(float)
    valid=np.isfinite(flux).all(axis=(1,2))
    t,flux=t[valid],flux[valid]
    assert len(t)>300
    cube=flux.reshape(len(t),-1)
    sky=np.argsort(np.median(cube,axis=0))[:30]
    background=np.median(cube[:,sky],axis=1)
    cube-=background[:,None]
    # Remove scattered-light extremes, preserving astrophysical changes on bright pixels.
    w=background<np.percentile(background,98)
    t,cube=t[w],cube[w]
    labels=np.floor((t-t.min())*48).astype(int)
    unique,ids=np.unique(labels,return_inverse=True)
    count=np.bincount(ids)
    tt=np.bincount(ids,weights=t)/count
    binned=np.zeros((len(tt),cube.shape[1]))
    np.add.at(binned,ids,cube)
    binned/=count[:,None]
    ref=np.median(binned,axis=0)
    centered=binned-ref
    # Each sector has a separate quadratic trend on each side of the downlink.
    tau=(tt-np.mean(tt))/np.ptp(tt)
    mat=np.column_stack([tau**k*(tau*sign>=0) for sign in (1,-1) for k in (0,1,2)])
    pc=np.linalg.svd(centered[:,sky],full_matrices=False)[0][:,:3]
    return tt,centered,positions,np.column_stack([mat,pc]),ref

def test(t,y,pos,nuis,row,sector,rng,span=1,draws=4095):
    h,w=11,11
    yy,xx=np.mgrid[:h,:w]
    curves=[]
    for p in (row.p1,row.p2):
        for k in (1,2):
            phase=2*np.pi*t*k/p
            curves.append(np.column_stack([np.cos(phase),np.sin(phase)]))
    result=[]
    for j,X in enumerate(curves):
        # Fit the other clock and both other harmonics as nuisance components.
        Z=np.column_stack([nuis]+[x for l,x in enumerate(curves) if l!=j])
        Q=np.linalg.qr(Z,mode='reduced')[0]
        U=X-Q@(Q.T@X)
        H=np.linalg.pinv(U)
        residual=y-Q@(Q.T@y)
        A=H@residual
        power=np.hypot(*A).reshape(h,w)
        obj=j//2
        a,b=pos[obj]
        radius=np.hypot(xx-a,yy-b)
        wt=np.exp(-.5*(radius/.85)**2).ravel()
        z=residual@wt
        amplitude=H@z
        ph=np.arctan2(amplitude[1],amplitude[0])
        # Contiguous blocks share signs to preserve short-timescale correlations.
        labels=np.floor((t-t[0])/span).astype(int)
        pieces=np.zeros((labels.max()+1,2))
        np.add.at(pieces,labels,H.T*z[:,None])
        signs=rng.choice([-1.,1.],size=(draws,len(pieces)))
        alt=signs@pieces
        observed=np.linalg.norm(amplitude)
        p=(1+(np.linalg.norm(alt,axis=1)>=observed-1.e-10).sum())/(1+draws)
        # Locate the maximum of the in-phase response over the entire stamp.
        spatial=(A.T@(amplitude/observed)).reshape(h,w)
        k,l=np.unravel_index(spatial.argmax(),spatial.shape)
        r,c=pos[1-obj]
        result.append(dict(row=row.row,sector=sector,side=obj+1,harmonic=j%2+1,
           period=[row.p1,row.p2][obj],n=len(t),span=span,p=p,semi_flux=observed,
           phase=ph,offset=radius[k,l],other=np.hypot(l-r,k-c),x=a,y=b,peak_x=l,peak_y=k,
           projected_sep=np.hypot(a-r,b-c),condition=np.linalg.cond(U)))
    return result
def main():
    rng=np.random.default_rng(6161)
    sample=pd.read_csv(HERE/'prior_screen.csv')
    rows=[]
    for i in [15,12,28,0,13]:
        row=next(sample[sample.row==i].itertuples())
        for sec in sectors(row):
            t,y,pos,nuis,ref=inputs(row,sec)
            assert np.isfinite(pos).all() and (pos>0).all() and (pos<11).all()
            for span in [1,.5,2]:
                rows.extend(test(t,y,pos,nuis,row,sec,rng,span))
            np.savez_compressed(ASSETS/f'bin{i}_{sec}.npz',t=t,y=y,pos=pos,nuis=nuis,ref=ref)
    df=pd.DataFrame(rows)
    df.to_csv(ASSETS/'signals.csv',index=False)
    primary=df[df.span==1]
    print(primary.groupby(['row','side','harmonic']).apply(lambda a:((a.p<=.01)&(a.offset<1.5)).sum(),include_groups=False).unstack())
    print(primary[primary.row==15].groupby(['side','harmonic']).p.min())
if __name__=='__main__':main()
