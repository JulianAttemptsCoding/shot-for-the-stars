"""SIMBAD by position (8") through an official mirror (cds.unistra.fr itself is offline). Every star named in the notes + the 72 eclipsing systems. Controls must be found."""
import io,json,requests,pandas as pd
from concurrent.futures import ThreadPoolExecutor
U=['https://simbad.idia.ac.za/simbad/sim-tap/sync','https://simbad.cfa.harvard.edu/simbad/sim-tap/sync']
def q(sql):
    for k in range(2):
        for u in U:
            try:
                r=requests.post(u,data=dict(request='doQuery',lang='adql',format='csv',query=sql),timeout=25)
                if r.status_code==200 and '<' not in r.text[:5]: return pd.read_csv(io.StringIO(r.text)),u
            except Exception as e: err=str(e)[:80]
    raise SystemExit('no mirror answered: '+err)
def tic(t):
    b={'service':'Mast.Catalogs.Filtered.Tic','format':'json','params':{'columns':'*','filters':[{'paramName':'ID','values':[str(t)]}]}}
    j=requests.post('https://mast.stsci.edu/api/v0/invoke',data={'request':json.dumps(b)},timeout=30).json()['data'][0]; return j['ra'],j['dec']
toi=pd.read_csv('moonshot/gaia_transits/data/toi.txt',sep='|',low_memory=False); T=lambda n:int(toi[toi.TOI==n]['TIC ID'].iloc[0])
L=[('CONTROL TOI-569',T(569.01)),('CONTROL HD 209458',420814525),('CONTROL TIC 320687387',320687387),('TOI-5761',428703516),('TOI-5307',T(5307.01)),('TOI-6493',T(6493.01)),('CTOI 290048573',290048573),('TIC 238067278',238067278)]
with ThreadPoolExecutor(5) as ex: P=list(ex.map(lambda x:tic(x[1]),L))
R=[(n,*p) for (n,_),p in zip(L,P)]
v=pd.read_csv('moonshot/selflens/front_final.csv'); t=pd.read_csv('moonshot/selflens/targets_front.csv').set_index('source_id'); c8=set(pd.read_csv('moonshot/selflens/final_mr.csv').source_id)
v=v[v.listed_elsewhere.isna()|(v.listed_elsewhere.astype(str).isin(['','False']))] if v.listed_elsewhere.isna().any() or v.listed_elsewhere.dtype==bool else v
R+=[(('NOTE4 ' if g in c8 else 'unlisted ')+str(g),t.ra[g],t.dec[g]) for g in v.source_id]
def one(r):
    n,a,d=r; x,u=q(f"SELECT TOP 5 oid, main_id, otype_txt, sp_type, nbref, DISTANCE(POINT('ICRS',ra,dec),POINT('ICRS',{a},{d}))*3600 AS sep FROM basic WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{a},{d},0.00222))=1"); return [(n,u.split('/')[2],*y) for y in x.sort_values('sep').itertuples(index=False)] or [(n,u.split('/')[2],None,'NOT IN SIMBAD',None,None,None,None)]
with ThreadPoolExecutor(5) as ex: O=[y for z in ex.map(one,R) for y in z]
o=pd.DataFrame(O,columns='name mirror oid main_id otype sp nbref sep'.split()); o.to_csv('moonshot/priorart/simbad.csv',index=False); print(len(R),'positions'); print(o.drop(columns='oid').to_string(index=False))
ids=[int(x) for x in o.oid.dropna()]
b,_=q(f"SELECT oidref, bibcode, title FROM has_ref JOIN ref ON oidbibref=oidbib WHERE oidref IN ({','.join(map(str,ids))}) ORDER BY oidref"); m=o.dropna(subset='oid').set_index('oid').name; b['name']=b.oidref.map(m); b=b[~b.name.str.contains('CONTROL')]; b.to_csv('moonshot/priorart/simbad_refs.csv',index=False)
for n,g in b.groupby('name'): print(n,'|',' ; '.join(f'{x.bibcode} {str(x.title)[:70]}' for x in g.itertuples())[:700])
