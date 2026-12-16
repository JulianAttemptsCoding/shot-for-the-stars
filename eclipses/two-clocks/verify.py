"""Recover dips in a separate 3x3 extraction from TESSCut, including missed events."""
from candidates import *


def pixels(star,i,fit,half):
    tic,_,key,ra,dec,_ = star
    with ZipFile(CACHE/f'alias_{key}_s{i}.zip') as z:
        with fits.open(io.BytesIO(z.read(z.namelist()[0]))) as h:
            x,y = WCS(h[2].header).world_to_pixel(SkyCoord(ra,dec,unit='deg'))
            d = h[1].data
            d = d[(d['QUALITY']==0)&np.isfinite(d['FLUX']).all(axis=(1,2))]
            t = d['TIME'].astype(float)
            f = d['FLUX'].astype(float)
    yy,xx = np.indices(f.shape[1:])
    f -= np.median(f[:,np.hypot(xx-x,yy-y)>3],axis=1)[:,None,None]
    flux = f[:,(abs(xx-x)<1.5)&(abs(yy-y)<1.5)].sum(axis=1)
    n = np.rint((t-fit[0])/fit[1])
    rows = []
    for cycle in np.unique(n):
        center = fit[0]+cycle*fit[1]
        dt = t-center
        inner = abs(dt)<half
        left = (dt < -3*half)&(dt > -6*half)
        right = (dt > 3*half)&(dt < 6*half)
        if min(inner.sum(),left.sum(),right.sum())<2:
            continue
        depth = 1-np.median(flux[inner])/np.median(flux[left|right])
        rows.append(dict(tic=tic,sector=i,cycle=int(cycle),prediction=center,depth=depth))
    return rows


def verify():
    sample = pd.read_csv(ROOT/'screen.csv').set_index('tic')
    results = []
    for a in pd.read_csv(ROOT/'candidates.csv').itertuples():
        tic = a.tic
        if tic==63894419:
            continue
        r = sample.loc[tic]
        star = (tic,a.source_id,str(tic),r.ra,r.dec,SECTORS[tic])
        for i in SECTORS[tic]:
            results.extend(pixels(star,i,[a.early_epoch,a.early_period],.045))
        assert abs(a.rv_period-a.period_d)<2*a.rv_sigma
        assert a.max_prediction_min<7 and a.late_count>=20
        assert a.max_wide*21<a.arcsec and a.max_offset<.2
        assert abs(a.period_d-a.moment_period)<.000003
        assert pd.read_csv(CACHE/f'alias_{tic}_eb').empty
        assert 'No associated EB entries' in (CACHE/f'alias_{tic}_vill').read_text()
    p = pd.DataFrame(results)
    print(p.groupby('tic').depth.agg(['min','median','max','count']))
    assert p.depth.min()>.03 and p.groupby('tic').cycle.nunique().min()>=40
    write(p,'pixels')


if __name__=='__main__':
    verify()
