"""Check source positions, flags and broad-line shifts in the LAMOST DR9 spectra."""
from verify import *
from astropy.io import fits
from scipy.optimize import least_squares
C=299792.458
stars=seed.copy()
for band in ['lrs','mrs']:
    catalog=pd.read_csv(data/('obslamost_dr9_'+band+'.csv'))
    delta,index=cKDTree(sky(stars)).query(sky(catalog))
    catalog['separation']=delta*206265
    catalog['source_id']=stars.source_id.to_numpy()[index]
    h=catalog[catalog.separation<2].copy()
    print(band,len(catalog),len(h))
    if band=='lrs':
        match=h
match['cz_kms']=C*match.z
match['sigma_kms']=C*match.z_err
match.to_csv(out/'lamost.csv',index=False)
print(match[['obsid','subclass','separation','cz_kms','sigma_kms']])
def fit_line(obs,wave,span):
    with fits.open(data/f'{obs}.fits') as hd:
        assert hd[0].header['HELIO'] and hd[0].header['VACUUM']
        d=hd[1].data[0]
        vel=C*np.log(d['WAVELENGTH'].astype(float)/wave)
        ok=(abs(vel)<span)&(d['IVAR']>0)&(d['ANDMASK']==0)
        v=vel[ok]
        scale=np.median(d['FLUX'][ok])
        y=d['FLUX'][ok]/scale
        err=d['IVAR'][ok]**(-.5)/scale
    def cost(p):
        center,width,amp,shape,base,slope=p
        m=base+slope*v/span-amp/(1+((v-center)/width)**2)**shape
        return (m-y)/err
    f=least_squares(cost,[-35,340,.6,1.,1.,0.],bounds=([-280,50,0,.35,.6,-.6],[280,1500,1.3,3.,1.7,.6]),loss='soft_l1')
    sigma=np.linalg.pinv(f.jac.T@f.jac)[0,0]**.5
    return [*f.x[:3],sigma,len(v)]
rows=[]
for obs in match.obsid:
    for name,wave in [('alpha',6564.61),('beta',4862.68),('gamma',4341.68),('delta',4102.89)]:
        for span in [1350,2100]:
            rows.append([obs,name,span,*fit_line(obs,wave,span)])
b=pd.DataFrame(rows,columns='obsid line window_kms centre_kms width_kms depth formal_error pixels'.split())
b.to_csv(out/'balmer.csv',index=False)
print(b[['obsid','line','window_kms','centre_kms','formal_error']].round(1).to_string(index=False))
