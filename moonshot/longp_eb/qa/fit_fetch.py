"""Download every SPOC (20 s/120 s), TESS-SPOC and QLP light curve for the given TIC numbers.
usage: python fit_fetch.py <cache folder> <tic,tic,...>
The MAST product list is queried first, so every sector with a light curve is found (not only predicted ones).
FITS files stay in the cache folder; nothing is trimmed or flattened here."""
import sys,os,json,time,requests,pandas as pd
from concurrent.futures import ThreadPoolExecutor
D=sys.argv[1]; T=[int(x) for x in sys.argv[2].split(',')]; os.makedirs(D,exist_ok=True)
def caom(tic):
    for k in range(5):
        try:
            r=requests.post('https://mast.stsci.edu/api/v0/invoke',data={'request':json.dumps({'service':'Mast.Caom.Filtered','format':'json','params':{'columns':'*','filters':[{'paramName':'target_name','values':[str(tic),f'{tic:016d}',f'TIC {tic}']},{'paramName':'dataproduct_type','values':['timeseries']}]}})},timeout=120).json()
            if r.get('status')=='COMPLETE': return pd.DataFrame(r['data']).assign(tic=tic)
        except Exception as e: print(tic,type(e).__name__)
        time.sleep(3+3*k)
with ThreadPoolExecutor(3) as ex: L=pd.concat([x for x in ex.map(caom,T) if x is not None],ignore_index=True)
L=L[L.provenance_name.isin(['SPOC','TESS-SPOC','QLP'])&L.dataURL.astype(str).str.endswith('.fits')]
L=L[['tic','sequence_number','provenance_name','t_exptime','dataURL','t_min','t_max','proposal_id']].sort_values(['tic','sequence_number','provenance_name'])
def get(u):
    f=os.path.join(D,os.path.basename(u))
    if os.path.exists(f) and os.path.getsize(f)>5000: return u,'cached'
    for k in range(4):
        try:
            r=requests.get('https://mast.stsci.edu/api/v0.1/Download/file?uri='+u,timeout=120)
            if r.status_code==200 and r.content[:6]==b'SIMPLE': open(f,'wb').write(r.content); return u,'ok'
        except Exception: pass
        time.sleep(2+2*k)
    return u,'FAILED'
with ThreadPoolExecutor(4) as ex: S=dict(ex.map(get,L.dataURL))
L['status']=L.dataURL.map(S); L['file']=L.dataURL.map(os.path.basename)
p=os.path.join(D,'products.csv')
if os.path.exists(p): L=pd.concat([pd.read_csv(p),L]).drop_duplicates('file',keep='last')
L.to_csv(p,index=False); print(L.status.value_counts().to_dict()); print(L.groupby(['tic','provenance_name']).sequence_number.apply(lambda s:[int(x) for x in sorted(s)]).to_string())
