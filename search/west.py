import pandas as pd,requests
from pathlib import Path
root=Path(__file__).resolve().parent
folder=root/'groups'
def fetch():
    s=pd.read_csv(root/'six_candidates.csv')
    ids=sorted(set(s.loc[s.seed.isin([35447,35428,91779,91814]),'source_id']))
    query="SELECT TOP 100 * FROM gaiadr4.gaia_source WHERE source_id IN ("+','.join(map(str,ids))+")"
    path=folder/'west_stars.csv'
    if not path.exists():
        r=requests.get('https://gea.esac.esa.int/tap-server/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query),timeout=150)
        r.raise_for_status()
        assert r.content.startswith(b'solution_id')
        path.write_bytes(r.content)
    for name,cat in [('apogee','III/286/catalog'),('lamost','V/164/dr5')]:
        p=folder/f'west_{name}.tsv'
        if p.exists():continue
        r=requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params={'-source':cat,'-c':'20.44 +57.34','-c.rm':45,'-out.max':10000,'-out.add':'_RAJ,_DEJ'},timeout=60)
        r.raise_for_status()
        print(name,len(r.content))
        p.write_bytes(r.content)
def extra():
    s=pd.read_csv(folder/'west_stars.csv')
    ids=','.join(map(str,sorted(s.source_id)))
    q="SELECT source_id,ra,dec,pmra,pmdec,pmra_error,pmdec_error,parallax,parallax_error,ruwe,phot_g_mean_mag FROM gaiadr3.gaia_source WHERE source_id IN ("+ids+")"
    path=folder/'west3.csv'
    if not path.exists():
        r=requests.get('https://gea.esac.esa.int/tap-server/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=120)
        r.raise_for_status()
        assert r.content.startswith(b'source_id')
        path.write_bytes(r.content)
    for k in (35447,91779):
        row=pd.read_csv(root/'six_fields.csv').set_index('seed').loc[k]
        path=folder/f'colour{k}.csv'
        if path.exists():continue
        cols='objID,raMean,decMean,nDetections,gMeanPSFMag,gMeanPSFMagErr,iMeanPSFMag,iMeanPSFMagErr'
        r=requests.get('https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.csv',params=dict(ra=row.ra,dec=row.dec,radius=.21,columns='['+cols+']',**{'nDetections.gte':4,'pagesize':100000}),timeout=120)
        r.raise_for_status()
        assert r.content.startswith(b'objID')
        path.write_bytes(r.content)
def further():
    jobs=[('simbad','https://simbad.harvard.edu/simbad/sim-tap/sync',"SELECT TOP 10000 main_id,otype,ra,dec,pmra,pmdec,plx_value,nbref FROM basic WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',20.44,57.34,.82))"),('infra','https://irsa.ipac.caltech.edu/TAP/sync',"SELECT TOP 90000 designation,ra,dec,j_m,k_m,ph_qual,cc_flg FROM fp_psc WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',20.44,57.34,0.66))")]
    for key,url,query in jobs:
        f=folder/f'west_{key}.csv'
        if not f.exists():
            r=requests.get(url,params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=95000,QUERY=query),timeout=110)
            r.raise_for_status()
            assert r.content.startswith((b'main_id',b'designation',b'"')),r.content[:110]
            f.write_bytes(r.content)
    for prefix in ['', 'med']:
        f=folder/('west_'+prefix+'spec.xml')
        if not f.exists():
            url='https://lamost.org/dr12/v1.1/'+prefix+'voservice/conesearch'
            r=requests.get(url,params=dict(RA=20.44,DEC=57.34,SR=.7),timeout=70)
            r.raise_for_status()
            assert b'VOTABLE' in r.content[:300]
            f.write_bytes(r.content)
