"""Compare true and shifted field astrometry before any catalog vetoes."""
from offsets import cache,root,targets,origin,shift,SkyCoord,np,pd,u
from astropy.coordinates import search_around_sky

def load(pattern):
    files=[cache/pattern.format(i) for i in range(0,len(targets),20)]
    assert all(f.exists() for f in files)
    return pd.concat([pd.read_csv(f) for f in files]).drop_duplicates('source_id')

actual=load('jul_wide{}.csv')
primary=actual.set_index('source_id').loc[targets.source_id].reset_index()

def sample(label,centers,field):
    i,j,r,_=search_around_sky(centers,SkyCoord(field.ra,field.dec,unit='deg'),32.4*u.arcsec)
    a=primary.iloc[i].reset_index(drop=True)
    b=field.iloc[j].reset_index(drop=True)
    assert set(i)==set(range(len(targets))) or label=='shifted'
    sig=abs(a.parallax-b.parallax)/np.hypot(a.parallax_error,b.parallax_error)
    dp=np.hypot(a.pmra-b.pmra,a.pmdec-b.pmdec)
    v=4.74*dp/a.parallax
    m=r.arcsec*1000/a.parallax*v**2/1774
    start=(r.arcsec>.3)&(a.source_id!=b.source_id)
    broad=start&(a.parallax>.25)&(np.hypot(a.pmra,a.pmdec)>2)&(sig<4)&(dp<1.3)
    quality=broad&(a.ruwe<1.6)&(b.ruwe<1.6)&(r.arcsec>.9)&(m<5)
    tight=quality&(r.arcsec<6)&(dp<.15)&(sig<2.1)
    if label=='true':
        assert broad.sum()==157
        assert {3033874742246494848,266583779637681408}<=set(a.source_id[tight])
    return pd.DataFrame(dict(field=label,primary=a.source_id,other=b.source_id,sep=r.arcsec,
                             dpm=dp,sigma=sig,mass_floor=m,quality=quality,tight=tight))[broad],int(start.sum())

out=[]
for k,c,f in [('true',origin,actual),('shifted',shift,load('offset_jul_{}.csv'))]:
    pairs,total=sample(k,c,f)
    print(k,total,len(pairs),pairs.quality.sum(),pairs.tight.sum())
    out.append(pairs)
pd.concat(out).to_csv(root/'offset_matches.csv',index=False,lineterminator='\n')
