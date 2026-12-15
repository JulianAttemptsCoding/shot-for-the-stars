"""Query individual VizieR member tables including the Hunt rejection list."""
from pathlib import Path
import requests
import io
import pandas as pd
from astropy.coordinates import SkyCoord
root=Path(__file__).resolve().parent
tables=['J/A+A/633/A99/members','J/A+A/640/A1/nodup','J/A+A/673/A114/members',
        'J/A+A/673/A114/membrej','J/A+A/675/A68/members','J/A+A/686/A42/members',
        'J/ApJS/266/36/table5','J/ApJS/267/34/table2','J/AJ/158/122/table1','J/AJ/160/279/table1']
url='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
def read_table(path):
    lines=[l for l in path.read_text(encoding='utf-8').splitlines() if l and not l.startswith('#')]
    if not lines:return pd.DataFrame()
    return pd.read_csv(io.StringIO('\n'.join([lines[0]]+lines[3:])),sep='\t')
def fetch_tables():
    folder=root/'data'
    for i,table in enumerate(tables+[tables[5],tables[9],'J/AJ/160/279/table2']):
        path=folder/f'vizmem{i}.tsv'
        if path.exists():continue
        params={'-source':table,'-c':'19.3029569 +68.1296113','-c.rm':20,'-out.max':50000,'-out.add':'_RAJ,_DEJ'}
        if i in (10,11):params.update({'-c':'326.07561 +62.03228','-c.rm':45})
        if i==12:
            path=folder/'vizmem_groups.tsv'
            if path.exists():continue
            params={'-source':table,'-out.max':20000}
        r=requests.get(url,params=params,timeout=90)
        r.raise_for_status()
        assert '#Name: '+table in r.text and '#Column' in r.text and 'error=' not in r.text.lower()
        path.write_bytes(r.content)
    for label,table in [('wds','B/wds/wds'),('elbadry','J/MNRAS/506/2269/catalog')]:
        path=folder/f'vizmem_{label}.tsv'
        if not path.exists():
            r=requests.get(url,params={'-source':table,'-c':'19.3029569 +68.1296113','-c.rm':7,'-out.add':'_RAJ,_DEJ','-out.max':10000},timeout=60)
            r.raise_for_status()
            assert '#Name: '+table in r.text and '#Column' in r.text
            path.write_bytes(r.content)
def check():
    s=pd.read_csv(root/'results/bright.csv')
    targets=SkyCoord(s.ra,s.dec,unit='deg')
    rows=[]
    for i,table in enumerate(tables):
        stars=read_table(root/'data'/f'vizmem{i}.tsv')
        if stars.empty:
            rows.append([table,0,None,0])
            continue
        assert 0<len(stars)<50000
        catalog=SkyCoord(stars['_RAJ2000'],stars['_DEJ2000'],unit='deg')
        dist=targets.match_to_catalog_sky(catalog)[1].arcsec
        rows.append([table,len(stars),dist.min(),sum(dist<2)])
    a=pd.DataFrame(rows,columns='catalogue rows nearest_arcsec matches_under_2arcsec'.split())
    print(a.round(2).to_string(index=False))
    a.to_csv(root/'results/vizier_members.csv',index=False,float_format='%.4f')
    groups=read_table(root/'data/vizmem_groups.tsv')
    candidates=read_table(root/'data/vizmem9.tsv')
    grouped=candidates.groupby('Group').size().rename('in_cone').reset_index()
    groupinfo=grouped.merge(groups[['Group','Dist','Nstars','GLON','GLAT']],on='Group',validate='one_to_one')
    assert len(groupinfo)==len(grouped)
    groupinfo.to_csv(root/'results/theia.csv',index=False)
    sets=pd.read_csv(root.parent/'search/audit_sources.csv')
    rows=[]
    for key in [15130,18164]:
        sample=sets[sets.k==key]
        coords=SkyCoord(sample.ra,sample.dec,unit='deg')
        for i,col in [(10,'Name'),(11,'Group')]:
            m=read_table(root/'data'/f'vizmem{i}.tsv')
            j,sep,_=coords.match_to_catalog_sky(SkyCoord(m._RAJ2000,m._DEJ2000,unit='deg'))
            hits=m.iloc[j[sep.arcsec<2]]
            count=hits[col].value_counts()
            rows.append([key,len(sample),tables[5 if i==10 else 9],len(hits),str(count.index[0]).strip() if len(count) else '-',count.iloc[0] if len(count) else 0])
    controls=pd.DataFrame(rows,columns='seed n table matches leading count'.split())
    print(controls.to_string(index=False))
    controls.to_csv(root/'results/membership_controls.csv',index=False)
    assert list(controls.matches)==[0,5,7,1]
if __name__=='__main__':check()
