"""Match the corridor sample and published HSC members to available velocity surveys."""
from west_bridge import link,root,sky,folder
from astropy.io.votable import parse_single_table
from astropy.coordinates import SkyCoord
import numpy as np
import pandas as pd
import io

def main():
    e=pd.read_csv(root/'west_endpoints.csv')
    d,l=link(e)
    q=pd.read_csv(root/'west_link_sample.csv')
    t=d[d.source_id.isin(q.source_id)|d.hsc].copy()
    t['set']=np.where(t.hsc,'HSC1001','corridor')
    assert len(t)==len(q)+sum(d.hsc)
    rows=[]
    def add(label,coords,rv,err,identifier):
        idx,sep,_=coords.match_to_catalog_sky(sky(t))
        for j in np.flatnonzero(sep.arcsec<2):
            u=t.iloc[idx[j]]
            rows.append([u.source_id,u['set'],label,sep.arcsec[j],rv[j],err[j],str(identifier[j]).strip(),u.logg,u.pl])
    a=pd.read_csv(folder/'hsc_simbad.csv')
    assert len(a)<20000
    add('SIMBAD',sky(a),a.rvz_radvel.values,np.full(len(a),np.nan),a.main_id.values)
    a=t.dropna(subset=['radial_velocity'])
    add('Gaia',sky(a),a.radial_velocity.values,a.radial_velocity_error.values,a.source_id.values)
    lines=[line for line in (folder/'hsc_apogee.tsv').read_text(encoding='utf8').splitlines() if line and not line.startswith('#')]
    a=pd.read_csv(io.StringIO('\n'.join([lines[0]]+lines[3:])),sep='\t')
    add('APOGEE',SkyCoord(a._RAJ2000,a._DEJ2000,unit='deg'),a.HRV.values,a.e_HRV.values,a.APOGEE.values)
    for name in ['low','med']:
        v=parse_single_table(str(folder/f'hsc_{name}.xml')).to_table(use_names_over_ids=True)
        if name=='med':
            v=v[(v['coadd']==1)&(v['band'].astype(str)=='B')]
            coords=SkyCoord(v['ra_obs'].data,v['dec_obs'].data,unit='deg')
            j,r,_=coords.match_to_catalog_sky(sky(t))
            selected=v[r.arcsec<2]['obsdate','rv_br1','rv_br1_err','rv_br_flag','rv_lasp1','snr','fibermask'].to_pandas()
            selected['source_id']=t.source_id.values[j[r.arcsec<2]]
            selected=selected.replace(-9999,np.nan)
            selected.sort_values(['source_id','obsdate']).to_csv(root/'west_link_quality.csv',index=False)
            rv,err=v['rv_br1'],v['rv_br1_err']
        else:
            rv,err=v['z']*299792.458,v['z_err']*299792.458
        add('LAMOST_'+name,SkyCoord(v['ra_obs'].data,v['dec_obs'].data,unit='deg'),rv,err,v['obsdate'])
    a=pd.DataFrame(rows,columns='source_id sample survey arcsec velocity error identifier logg pl'.split())
    a['velocity']=pd.to_numeric(a.velocity,errors='coerce')
    a['error']=pd.to_numeric(a.error,errors='coerce')
    a.loc[a.velocity<=-999,'velocity']=np.nan
    a.loc[a.error<=0,'error']=np.nan
    a.sort_values(['sample','source_id','survey']).to_csv(root/'west_link_spectra.csv',index=False,float_format='%.6f')
    print(a.groupby(['sample','survey']).source_id.nunique())
    print(a[~a.survey.isin(['SIMBAD','Gaia'])][['source_id','survey','velocity','logg']].head(6).to_string(index=False))
if __name__=='__main__':main()
