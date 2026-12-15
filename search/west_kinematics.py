"""Common space-motion test using sky projection and full resampling of each peak."""
from west_members import sample,sky,root,folder,parse_single_table
from six_vizier import tables
import numpy as np
import pandas as pd
import io
from astropy.coordinates import SkyCoord

def project(t,vr):
    ra,dec=np.radians([t.ra,t.dec])
    east=np.array([-np.sin(ra),np.cos(ra),ra*0])
    north=np.array([-np.cos(ra)*np.sin(dec),-np.sin(ra)*np.sin(dec),np.cos(dec)])
    # Cartesian velocity in proper motion units at a common parallax.
    A,D=np.radians([20.44,57.34])
    v=np.array([np.cos(A)*np.cos(D),np.sin(A)*np.cos(D),np.sin(D)])*vr*.341/4.74047
    v+=np.array([-np.sin(A),np.cos(A),0])*(-1.15)
    v+=np.array([-np.cos(A)*np.sin(D),-np.sin(A)*np.sin(D),np.cos(D)])*(-1.14)
    return np.c_[t.pmra-v@east,t.pmdec-v@north]

def motion(t):
    rng=np.random.default_rng(34702)
    rows=[]
    for cut in [.10,.16]:
        x=t[t.pm<cut]
        for vr in [-90,-67,-45,0]:
            for offset in [0,.02,.04]:
                diff=0
                for group,sign in [('35447',1),('91779',-1)]:
                    a=x[x.region==group]
                    pm=project(a,vr)
                    idx=rng.integers(len(a),size=(10000,len(a)))
                    diff+=sign*(np.median(pm[idx],axis=1)+rng.normal(0,offset,size=(len(idx),2)))
                rows.append([cut,vr,offset,*np.percentile(diff,[2.5,50,97.5],axis=0).ravel()])
    result=pd.DataFrame(rows,columns='cut rv floor lo_ra lo_dec mid_ra mid_dec hi_ra hi_dec'.split())
    result.to_csv(root/'west_motion.csv',index=False,float_format='%.6f')
    print(result[result.rv==-67].round(3).to_string(index=False))

def check(t):
    rows=[]
    def match(name,pos):
        j,r,_=sky(t).match_to_catalog_sky(pos)
        rows.append([name,len(pos),sum(r.arcsec<2),','.join(map(str,t.source_id[r.arcsec<2]))])
    for i,name in enumerate(tables+['apogee','lamost']):
        f=folder/(f'vscan0_{i}.tsv' if i<len(tables) else f'west_{name}.tsv')
        lines=[l for l in f.read_text(encoding='utf8').splitlines() if l and not l.startswith('#')]
        if not lines:
            rows.append([name,0,0,''])
            continue
        a=pd.read_csv(io.StringIO('\n'.join([lines[0]]+lines[3:])),sep='\t')
        match(name,SkyCoord(a._RAJ2000,a._DEJ2000,unit='deg'))
    h=pd.read_csv(root.parent/'cassiopeia/data/noc_mem.csv')
    match('noc_mem',SkyCoord(l=h.l,b=h.b,unit='deg',frame='galactic'))
    h=pd.read_parquet(folder/'UCC_members.parquet',columns=['Source','RA_ICRS','DE_ICRS'])
    assert not t.source_id.isin(h.Source).any()
    h=h[h.RA_ICRS.between(19,22)&h.DE_ICRS.between(56,59)]
    match('UCC',SkyCoord(h.RA_ICRS,h.DE_ICRS,unit='deg'))
    match('SIMBAD',sky(pd.read_csv(folder/'west_simbad.csv')))
    for name in ['spec','medspec']:
        a=parse_single_table(str(folder/f'west_{name}.xml')).to_table(use_names_over_ids=True)
        pos=SkyCoord(a['ra_obs'].data,a['dec_obs'].data,unit='deg')
        match(name,pos)
        if name=='medspec':
            g=sample()
            giant=g[g.source_id==413013096101229440].iloc[0]
            obs=a[(pos.separation(sky(giant)).arcsec<2)&(a['coadd']==1)]
            obs['obsdate','band','rv_br1','rv_br1_err','rv_lasp1','teff_lasp','logg_lasp','feh_lasp'].write(root/'west_giant.csv',format='ascii.csv',overwrite=True)
    out=pd.DataFrame(rows,columns=['table','records','matches','source_ids'])
    out.to_csv(root/'west_prior.csv',index=False)
    print(out[out.matches>0].to_string(index=False))

if __name__=='__main__':
    m=pd.read_csv(root/'west_uncut.csv',dtype={'region':str})
    t=sample().merge(m.loc[(m.faint==0)&(m.component_weight>.8),['source_id','region','component_weight']],on='source_id').sort_values('source_id')
    assert len(t)==42
    t.to_csv(root/'west_shortlist.csv',index=False,float_format='%.8f')
    motion(t)
    check(t)
