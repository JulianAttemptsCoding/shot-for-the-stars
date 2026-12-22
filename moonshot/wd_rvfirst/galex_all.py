"""GALEX (MAST) photometry within 4" for every dark-companion target; resumable. Output: galex.csv (best FUV and NUV detection per star)."""
import os,sys,json,threading,requests,pandas as pd
from concurrent.futures import ThreadPoolExecutor
os.chdir(os.path.dirname(os.path.abspath(__file__))); J='../../.moonshot-local/galex.jsonl'
a=pd.concat([pd.read_csv(x) for x in (sys.argv[1:] or ['targets_sel.csv','targets_long.csv','targets_wide.csv'])]).drop_duplicates('source_id')
done={json.loads(l)['sid'] for l in open(J)} if os.path.exists(J) else set(); lock=threading.Lock()
def one(r):
    q={'service':'Mast.Galex.Catalog','params':{'ra':r.ra,'dec':r.dec,'radius':4/3600},'format':'json','pagesize':50,'page':1}
    for _ in range(3):
        try:
            x=requests.post('https://mast.stsci.edu/api/v0/invoke',data={'request':json.dumps(q)},timeout=60).json()
            if x.get('status')!='COMPLETE': continue
            with lock: open(J,'a').write(json.dumps({'sid':int(r.source_id),'d':[{k:y.get(k) for k in ('distance_arcmin','survey','fuv_mag','fuv_magerr','nuv_mag','nuv_magerr','fuv_exptime','nuv_exptime','fuv_artifact')} for y in x['data']]})+'\n')
            return 1
        except Exception: pass
    return 0
todo=[r for r in a.itertuples() if int(r.source_id) not in done]
with ThreadPoolExecutor(6) as ex: ok=sum(ex.map(one,todo))
print('todo',len(todo),'ok',ok)
o=[]
for l in open(J):
    j=json.loads(l); f=[y for y in j['d'] if (y['fuv_mag'] or -999)>0]; n=[y for y in j['d'] if (y['nuv_mag'] or -999)>0]
    f=min(f,key=lambda y:y['fuv_magerr'] or 9) if f else {}; n=min(n,key=lambda y:y['nuv_magerr'] or 9) if n else {}
    o.append(dict(source_id=j['sid'],galex=len(j['d']),fuv=f.get('fuv_mag'),fuv_err=f.get('fuv_magerr'),fuv_exp=max([y.get('fuv_exptime') or 0 for y in j['d']],default=0),nuv=n.get('nuv_mag'),nuv_err=n.get('nuv_magerr')))
pd.DataFrame(o).to_csv('galex.csv',index=False); d=pd.DataFrame(o); print('stars',len(d),'with GALEX',(d.galex>0).sum(),'FUV',d.fuv.notna().sum())
