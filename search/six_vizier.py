from pathlib import Path
import requests,pandas as pd,io
from astropy.coordinates import SkyCoord
root=Path(__file__).resolve().parent
folder=root/'groups'
tables=['J/A+A/633/A99/members','J/A+A/640/A1/nodup','J/A+A/673/A114/members','J/A+A/673/A114/membrej','J/A+A/675/A68/members','J/A+A/686/A42/members','J/ApJS/266/36/table5','J/ApJS/267/34/table2','J/AJ/158/122/table1','J/AJ/160/279/table1']
def check():
    targets=pd.read_csv(root/'six_candidates.csv')
    rows=[]
    for j,(ra,dec,r,seeds) in enumerate([(20.44,57.34,49,[35447,91779]),(21.79,58.26,55,[73259,74835,70403]),(52.238,62.36,40,[52882])]):
        for i,table in enumerate(tables):
            f=folder/f'vscan{j}_{i}.tsv'
            if not f.exists():
                params={'-source':table,'-c':f'{ra} +{dec}','-c.rm':r,'-out.max':50000,'-out.add':'_RAJ,_DEJ'}
                res=requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params=params,timeout=65)
                res.raise_for_status()
                assert '#Name: '+table in res.text and '#Column' in res.text and 'error=' not in res.text.lower()
                f.write_bytes(res.content)
            lines=[l for l in f.read_text(encoding='utf8').splitlines() if l and not l.startswith('#')]
            a=pd.read_csv(io.StringIO('\n'.join([lines[0]]+lines[3:])),sep='\t') if lines else pd.DataFrame()
            assert len(a)<50000
            for k in seeds:
                s=targets[targets.seed==k]
                hits=0
                if len(a):
                    idx,d,_=SkyCoord(s.ra,s.dec,unit='deg').match_to_catalog_sky(SkyCoord(a._RAJ2000,a._DEJ2000,unit='deg'))
                    hits=sum(d.arcsec<2)
                    if hits:print(k,table,hits,a.iloc[idx[d.arcsec<2][0],2:6].to_dict(),flush=True)
                rows.append([k,table,len(s),len(a),hits])
    pd.DataFrame(rows,columns=['seed','table','n','field_rows','matches']).to_csv(root/'six_overlaps.csv',index=False)
if __name__=='__main__':check()
