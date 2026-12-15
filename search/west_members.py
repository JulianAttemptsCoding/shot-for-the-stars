import pandas as pd,numpy as np
from astropy.coordinates import SkyCoord
from west_physical import folder,root,fetch
def sky(d):
    return SkyCoord(d.ra,d.dec,unit='deg')
def sample():
    fetch()
    d=pd.read_csv(folder/'phys.csv')
    assert len(d)<80000 and d.source_id.is_unique
    d['pl']=d.parallax-d.tentative_parallax_bias
    d['pm']=np.hypot(d.pmra+1.15,d.pmdec+1.14)
    d['r']=sky(d).separation(SkyCoord(20.44,57.34,unit='deg')).arcmin
    pos=pd.read_csv(root/'six_fields.csv').set_index('seed').loc[[35447,91779]]
    d['nearest']=sky(d).match_to_catalog_sky(sky(pos))[1].arcmin
    s=pd.read_csv(root/'six_candidates.csv')
    d['group']='field'
    for k in [35447,91779]:
        d.loc[d.source_id.isin(s[s.seed==k].source_id),'group']=str(k)
    t=pd.read_csv(root/'west_between.csv')
    for name,a in [('bright',t.phot_g_mean_mag<18.5),('faint',t.phot_g_mean_mag>=18.5)]:
        d.loc[d.source_id.isin(t.source_id[a]),'group']=name
    return d

from astropy.io.votable import parse_single_table
import io
def cross():
    d=sample()
    t=d[d.group!='field'].copy()
    assert len(t)==98
    t.sort_values('source_id').to_csv(root/'west_estimates.csv',index=False,float_format='%.8f')
    rows=[]
    for label in ['apogee','lamost','spec','medspec','infra','simbad']:
        if label in ('apogee','lamost'):
            lines=[l for l in (folder/f'west_{label}.tsv').read_text(encoding='utf8').splitlines() if l and not l.startswith('#')]
            a=pd.read_csv(io.StringIO('\n'.join([lines[0]]+lines[3:])),sep='\t')
            pos=SkyCoord(a._RAJ2000,a._DEJ2000,unit='deg')
        elif label in ('spec','medspec'):
            a=parse_single_table(str(folder/f'west_{label}.xml')).to_table(use_names_over_ids=True)
            pos=SkyCoord(a['ra_obs'].data,a['dec_obs'].data,unit='deg')
        else:
            a=pd.read_csv(folder/f'west_{label}.csv',dtype={'cc_flg':str})
            if label=='infra':a=a[(a.ph_qual=='AAA')&(a.cc_flg=='000')]
            pos=sky(a)
        j,sep,_=sky(t).match_to_catalog_sky(pos)
        for group in sorted(t.group.unique()):
            m=t.group==group
            rows.append([group,label,sum(m),sum(m&(sep.arcsec<1)),sum(m&(sep.arcsec<2)),sum(m&(sep.arcsec<5))])
        print(label,sum(sep.arcsec<2),t.source_id[(sep.arcsec<2)&(t.group.isin(['bright','faint']))].tolist()[:6])
    pd.DataFrame(rows,columns='group survey stars within1 within2 within5'.split()).to_csv(root/'west_spectra.csv',index=False)
if __name__=='__main__':cross()
