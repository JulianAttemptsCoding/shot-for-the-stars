"""Which cached Zenodo files (and record descriptions) mention our TOIs by NAME or TIC? Bulk pipeline tables (AutoTTV) and plain TOI lists are shown only as counts. python -I"""
import sys,os,re,csv,json,zipfile,io
from collections import defaultdict
C='.moonshot-local/zen_sweep'; R=json.load(open(C+'/_index.json',encoding='utf-8')); L=list(csv.DictReader(open('moonshot/priorart/ids.csv')))
N={}
for r in L:
    m=re.match(r'NOTE (\S+) (\d+)\.01',r['set'])
    if m: N[m[2]]=(m[1],r['tic'])
for x in ('5761','5307','6493'): N.setdefault(x,('kepler1541',''))
tic={v[1]:k for k,v in N.items() if v[1]}; H=defaultdict(dict)
def scan(rec,name,s):
    for m in re.finditer(r'(?<![\w.])(?:TOI[- ]?0*(\d{3,4})(?:\.01)?|(\d{3,4})\.01|(\d{6,10}))(?![\d])',s):
        k=m[1] or m[2] or tic.get(m[3]); 
        if k in N and rec not in H[k]: a=max(0,m.start()-60); H[k][rec]=(name,re.sub(r'\s+',' ',s[a:m.end()+130]))
for k,x in R.items(): scan(k,'DESCRIPTION',re.sub('<[^>]+>',' ',x['metadata']['title']+' '+x['metadata'].get('description','')))
E=('.csv','.txt','.md','.tsv','.dat','.json','.tex','.html','.ecsv','.mrt')
for f in os.listdir(C):
    if f[0]=='_': continue
    rec=f.split('_')[0]; b=open(f'{C}/{f}','rb').read()
    if f.lower().endswith('.zip'):
        try: z=zipfile.ZipFile(io.BytesIO(b))
        except Exception: continue
        for n in z.namelist():
            if n.lower().endswith(E) and z.getinfo(n).file_size<12e6: scan(rec,f[-30:]+':'+n[-40:],z.read(n).decode('utf-8','ignore'))
    else: scan(rec,f[-40:],b.decode('utf-8','ignore'))
for k in sorted(N,key=lambda k:(N[k][0],int(k))):
    q={a:b for a,b in H[k].items() if 'AutoTTV' not in R[a]['metadata']['title']}; print(f'# {N[k][0]} TOI-{k}: {len(q)} records'); 
    for a,(n,s) in q.items(): print('    ',a,R[a]['metadata'].get('publication_date','')[5:],(R[a]['metadata'].get('creators') or [{'name':''}])[0]['name'][:12],'|',n[:45],'|',s[:190])
