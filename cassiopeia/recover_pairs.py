from imaging import root,out,data,pd
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
import numpy as np
import warnings
from astropy.wcs import FITSFixedWarning
warnings.filterwarnings("ignore",category=FITSFixedWarning)
s=pd.read_csv(out/'pair_candidates.csv')
br=pd.read_csv(out/'bright.csv').set_index('source_id')
allstars=pd.read_csv(data/'pairs_dr3.csv')
def setup(i,band):
    image,h=fits.getdata(data/f'cut{i}{band}.fits',header=True)
    w=WCS(h)
    p=s.iloc[i]
    b=br.loc[p.primary]
    a=np.array(w.world_to_pixel_values(b.ra,b.dec))
    f=np.array(w.world_to_pixel_values(p.ra,p.dec))
    xy=np.array(w.world_to_pixel_values(allstars.ra.values,allstars.dec.values)).T
    keep=(xy.min(axis=1)>25)&(xy.max(axis=1)<375)&(np.linalg.norm(xy-a,axis=1)>35)&allstars.phot_g_mean_mag.between(14.5,19.0)
    return image.astype(float),a,f,xy[keep]
# Register comparison stars by centroid, then measure light at the same offset
# relative to every primary. A fitted local plane absorbs background gradients.
from scipy.optimize import least_squares
def patch(im,p,n):
    y,x=np.mgrid[-n:n+1,-n:n+1]
    return map_coordinates(im,[y+p[1],x+p[0]],order=1,mode='constant',cval=np.nan)
def register(im,p):
    q=p.copy()
    for _ in range(5):
        a=patch(im,q,5)
        y,x=np.mgrid[-5:6,-5:6]
        v=np.maximum(0,a-np.nanmedian(a))*np.exp(-(x*x+y*y)/12)
        if not np.isfinite(v).all() or v.sum()<=0:return None
        q+=np.array([(v*x).sum(),(v*y).sum()])/v.sum()
    return q if np.linalg.norm(q-p)<1.5 else None
def mad(x):
    return 1.4826*np.median(abs(x-np.median(x)))
def measure(i,band):
    im,a,f,xy=setup(i,band)
    noise=mad(im[np.isfinite(im)])
    positions=[]
    for p in [a,*xy]:
        q=register(im,p)
        if q is None:
            assert not np.array_equal(p,a)
            continue
        stamp=patch(im,q,6)
        peak=stamp[6,6]-np.median(stamp)
        if np.isfinite(peak) and peak>18*noise:positions.append(q)
        elif np.array_equal(p,a):raise ValueError('weak primary')
    ps=np.array([patch(im,q,6) for q in positions])
    sub=ps-np.median(ps,axis=(1,2))[:,None,None]
    heights=sub[:,6,6]
    template=np.median(sub[1:]/heights[1:,None,None],axis=0)
    y,x=np.mgrid[-5:6,-5:6]
    t=template[1:-1,1:-1].copy()
    t-=t.mean()
    points=np.array(positions)+(f-a)
    patches=np.array([patch(im,q,5) for q in points])/heights[:,None,None]
    # Remove primary halo at the candidate offset using matched field stars.
    patches=patches[np.isfinite(patches).all(axis=(1,2))]
    assert len(patches)>=5
    halo=np.median(patches[1:],axis=0)
    residual=(patches-halo)*heights[0]
    def fit(d):
        return (d*t).sum(axis=(-1,-2))/(t*t).sum()
    amps=fit(residual)
    scatter=max(mad(amps[1:]),noise/np.linalg.norm(t))
    def difference(param):
        dx,dy,height,background,slopex,slopey=param
        model=map_coordinates(template,[y+6-dy,x+6-dx],order=1,mode='nearest')
        return ((height*model+background+x*slopex+y*slopey-residual[0])/noise).ravel()
    sol=least_squares(difference,[0,0,amps[0],0,0,0],bounds=([-1.9,-1.9]+[-np.inf]*4,[1.9,1.9]+[np.inf]*4),loss='soft_l1')
    offset=np.hypot(*sol.x[:2])*.25
    return [i+1,band,len(amps)-1,amps[0]/heights[0],amps[0]/scatter,offset,sol.x[2]/heights[0],(amps[1:]>=amps[0]).sum()]
rows=[measure(i,band) for i in range(5) for band in 'riz']
summary=pd.DataFrame(rows,columns='lead band refs contrast contrast_over_scatter offset_arcsec free_contrast refs_ge'.split())
summary.to_csv(out/'image_contrast.csv',index=False,float_format='%.6f')
from scipy.optimize import least_squares
def blind(i,band,ref=None):
    im,a,f,xy=setup(i,band)
    if ref is not None:
        f=xy[ref]+f-a
        a=xy[ref]
    # Use the Gaia primary, never the companion angle, to find a residual peak.
    y,x=np.mgrid[-14:15,-14:15]
    cx,cy=np.rint(a).astype(int)
    z=im[cy+y,cx+x]
    noise=1.4826*np.nanmedian(abs(im-np.nanmedian(im)))
    def profile(h,u,v,w,e,r,b):
        dx=x-u
        dy=y-v
        return h*(1+((dx+e*dy)**2+(dy*r)**2)/w**2)**(-b)
    def model(p):
        main=profile(*p[:7])+p[7]+x*p[8]+y*p[9]
        if len(p)>10:main+=profile(*p[10:],*p[3:7])
        return main
    def err(p):return ((model(p)-z)/noise).ravel()
    h=z[14,14]-np.median(z)
    if not np.isfinite(z).all() or h<18*noise:return None
    lo=[0,-2,-2,1,-.5,.6,1.2,-np.inf,-np.inf,-np.inf]
    hi=[3*h,2,2,10,.5,1.6,10,np.inf,np.inf,np.inf]
    fit=least_squares(err,[h,0,0,3,0,1,2.7,np.median(z),0,0],bounds=(lo,hi),loss='soft_l1')
    rem=z-model(fit.x)
    from scipy.ndimage import gaussian_filter
    signal=gaussian_filter(rem,1.25)
    radius=np.hypot(x-fit.x[1],y-fit.x[2])
    peak=np.unravel_index(np.argmax(np.where((radius>4)&(radius<13),signal,-np.inf)),x.shape)
    px=x[peak]
    py=y[peak]
    dual=least_squares(err,[*fit.x,min(h*.9,max(1,rem[peak])),px,py],bounds=(lo+[0,px-2,py-2],hi+[h,px+2,py+2]),loss='soft_l1')
    dx,dy=dual.x[-2:]-dual.x[1:3]
    diff=(np.array([dx,dy])-(f-a))*.25
    return [i+1,band,np.hypot(dx,dy)*.25,*diff,np.linalg.norm(diff),dual.x[10]/dual.x[0],fit.cost-dual.cost]
test=pd.DataFrame([blind(i,b) for i in [0,1] for b in 'riz'],columns='lead band separation dx dy error contrast loss_reduction'.split())
test.to_csv(out/'image_recovery.csv',index=False,float_format='%.6f')
assert test.error.max()<.2
controls=[]
for i in [0,1]:
    for band in 'riz':
        im,a,f,xy=setup(i,band)
        for k in range(len(xy)):
            result=blind(i,band,k)
            if result is not None:controls.append(result)
ctrl=pd.DataFrame(controls,columns=test.columns)
a=ctrl.groupby(['lead','band']).error.agg(['size','min','median']).reset_index()
a.to_csv(out/'image_controls.csv',index=False,float_format='%.6f')
print(a.round(3).to_string(index=False))
