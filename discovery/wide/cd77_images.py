"""SkyMapper DR4 differential check at fixed Gaia positions, no source search."""
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates

HERE=Path(__file__).resolve().parent
META=HERE/'checks/cd77_sky.xml'
CACHE=HERE.parents[1]/'search/groups'
IDS=['5779382867667792128','5779382867668852864','5779383451783347328']


def fetch(index,record,kind):
    path=CACHE/f'cd77_{index}_{kind}.fits'
    if not path.exists():
        res=requests.get(record['get_'+kind],timeout=30)
        res.raise_for_status()
        assert res.content.startswith(b'SIMPLE')
        path.write_bytes(res.content)
    return fits.getdata(path,header=True)


def scatter(x):
    return 1.4826*np.median(abs(x-np.median(x)))


def measure(index,record,stars,scale,recenter=False):
    data,h=fetch(index,record,'fits')
    mask,_=fetch(index,record,'mask')
    assert data.shape==mask.shape and h['FILTER']==record['band']
    year=2000+(h['MJD-OBS']-51544.5)/365.25
    ra=stars.ra+(year-2017.5)*stars.pmra/(3.6e6*np.cos(np.radians(stars.dec)))
    dec=stars.dec+(year-2017.5)*stars.pmdec/3.6e6
    core,near,far=WCS(h).all_world2pix(np.column_stack([ra,dec]),0)
    # Check how sensitive the halo subtraction is to the WCS zero point.
    delta=np.zeros(2)
    if recenter:
        ix,iy=np.rint(core).astype(int)
        patch=data[iy-5:iy+6,ix-5:ix+6].astype(float)
        yy,xx=np.mgrid[-5:6,-5:6]
        wt=np.maximum(0,patch-np.median(patch[xx**2+yy**2>=25]))
        delta=np.array([ix+np.average(xx,weights=wt),iy+np.average(yy,weights=wt)])-core
        core,near,far=core+delta,near+delta,far+delta
    radius=np.linalg.norm(near-core)
    assert 8.8<radius<9.3 and 450<np.linalg.norm(far-core)<470
    sigma=float(record['mean_fwhm'])/.4976/2.355*scale
    # Compare mirrored halo samples, all on the same radial grid.
    y,x=np.mgrid[-3:4,-3:4]
    shape=np.exp(-(x*x+y*y)/(2*sigma**2))/(2*np.pi*sigma**2)
    use=x*x+y*y<=10
    design=np.column_stack([shape[use],np.ones(use.sum()),x[use],y[use]])
    weights=np.linalg.pinv(design)[0]
    assert abs(weights@shape[use]-1)<1e-8
    def sample(origin,vector,angle):
        a,b=np.cos(angle),np.sin(angle)
        xx,yy=vector
        points=[origin[1]+b*(x+xx)+a*(y+yy),origin[0]+a*(x+xx)-b*(y+yy)]
        pixels=map_coordinates(data,points,order=1)
        flags=map_coordinates((mask!=0).astype(float),points,order=1)
        return pixels[use],bool(flags[use].any())
    def ring(center,offset,angles):
        return [sample(center,offset,a)[0] for a in angles]
    theta=np.deg2rad(np.arange(45,316,30))
    near_controls=ring(core,near-core,theta)
    far_controls=ring(far,[14,0],theta)
    inner,flag1=sample(core,near-core,0)
    outer,flag2=sample(far,[0,0],0)
    flagged=sample(core,[0,0],0)[1]
    a=np.asarray(near_controls)@weights
    b=np.asarray(far_controls)@weights
    fn=float(inner@weights-np.median(a))
    ff=float(outer@weights-np.median(b))
    # Inject an outer-star-like residual into the equal-radius controls.
    injection=outer-np.median(far_controls,axis=0)
    shifted=(np.asarray(near_controls)+injection)@weights-np.median(a)
    return dict(index=index,image=record['unique_image_id'],band=h['FILTER'],scale=scale,
                recentered=recenter,shift_px=np.linalg.norm(delta),
                core_flag=flagged,near_flag=flag1,far_flag=flag2,near_counts=fn,
                near_scatter=scatter(a),near_control_max=max(a)-np.median(a),
                far_counts=ff,far_scatter=scatter(b),far_control_max=max(b)-np.median(b),
                recoveries=int(sum(shifted>max(a)-np.median(a))),trials=len(a),
                relative_mag=-2.5*np.log10(fn/ff) if min(fn,ff)>0 else np.nan)


def main():
    stars=pd.read_csv(HERE/'checks/colors.csv',dtype={'source_id':str}).set_index('source_id').loc[IDS]
    tree=ET.parse(META)
    cols=[x.get('name') for x in tree.findall('.//{*}FIELD')]
    rows=[dict(zip(cols,[x.text for x in y])) for y in tree.findall('.//{*}TR')]
    table=pd.DataFrame([measure(i,rows[i],stars,factor,center) for i in (6,19,42,43,44)
                        for factor in (1,.85,1.15) for center in (False,True)])
    table.to_csv(HERE/'cd77_contrast.csv',index=False)
    print(table[table.scale==1][['index','shift_px','near_counts','near_scatter','near_control_max',
                               'far_counts','far_control_max','recoveries']].round(2).to_string(index=False))
    print(table.groupby('index').relative_mag.agg(['min','max']).round(3))


if __name__=='__main__':
    main()
