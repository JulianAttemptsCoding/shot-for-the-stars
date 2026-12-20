"""Verify the exact epoch spectrum and model-use flags for the six components."""
import xml.etree.ElementTree as ET
from actual import *
from astropy.table import Table

def load(what):
    sample=pd.read_csv(ROOT/'prior_screen.csv',dtype={'source1':str,'source2':str})
    ids=','.join(sample.loc[i,k] for i in ROWS for k in ['source1','source2'])
    file=ROOT/'scans'/(what+'.zip')
    if not file.exists():
        p=dict(ID=ids,RELEASE='Gaia DR4',RETRIEVAL_TYPE=what,FORMAT='votable',DATA_STRUCTURE='DATAMODEL_STANDARD',USE_ZIP_ALWAYS='true')
        r=requests.get(URL,params=p,timeout=340)
        r.raise_for_status()
        assert r.content[:2]==b'PK'
        file.write_bytes(r.content)
    return zipfile.ZipFile(file)

def main():
    rows=[]
    with load('EPOCH_SPECTRUM_RVS') as z:
        for f in z.namelist():
            root=ET.fromstring(z.read(f))
            d={p.get('name'):p.get('value') for p in root.findall('.//{*}PARAM')}
            assert d['is_contaminated'] in ('T','F')
            rows.append(dict(source_id=d['source_id'],transit_id=int(d['transit_id']),contaminated=d['is_contaminated']=='T',
                 nccd=int(d['combined_ccds']),deblended=int(d['deblended_ccds'])))
    rvused=set()
    with load('EPOCH_FLAGS_NSS') as z:
        for f in z.namelist():
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                t=Table.read(io.BytesIO(z.read(f)),format='votable')
            rvused.update(int(row['transit_id']) for row in t if row['rv_used'] and str(row['solution_type']) in ['SB1','SB2'])
    spectra=pd.DataFrame(rows)
    spectra['used_orbit']=spectra.transit_id.isin(rvused)
    visits=pd.read_csv(ROOT/'scan_visits.csv',dtype={'source_id':str})
    result=visits.merge(spectra,on=['source_id','transit_id'],validate='1:1')
    assert len(result)==len(spectra)==len(visits)
    result.to_csv(ROOT/'spectral_flags.csv',index=False)
    for s,x in result.groupby('source_id'):
        clean=x[(~x.contaminated)&(x.deblended==0)]
        period=blind(*(clean[k].to_numpy() for k in ['obs_time_rv','radial_velocity','radial_velocity_error']))[0] if len(clean)>=12 else np.nan
        print(s,len(x),x.contaminated.sum(),(x.deblended>0).sum(),x.used_orbit.sum(),len(clean),round(period,6))
if __name__=='__main__':
    main()
