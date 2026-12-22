"""Search the FILES of 2026 Zenodo records for our star IDs. Records are data only: nothing from them is executed. usage: python -I zenodo_sweep.py ids.csv cachedir out.csv"""
import sys,os,re,csv,json,time,zipfile,io,urllib.request,urllib.parse
from concurrent.futures import ThreadPoolExecutor
I=list(csv.DictReader(open(sys.argv[1]))); C=sys.argv[2]; T0=time.time(); BUD=480
Q=['"Gaia DR4" TESS eclipsing','"Gaia DR4" eclipsing binaries','"Gaia DR4" TESS','"Gaia DR4" white dwarf TESS','eclipsing binary TESS new','long-period eclipsing binaries','"single-lined" TESS eclipse','self-lensing TESS','white dwarf companion TOI','"Gaia DR4" transiting','Mukhanov TESS','Kadlec TESS','Wallner eclipsing','Chopard-Vilhem']
def get(u,n=3):
    for k in range(n):
        try: return urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'python'}),timeout=40).read()
        except Exception as e: time.sleep(4*(k+1))
R={}; fail=[]; IX=C+'/_index.json'
MUST=[25226268,24677051,24876885,24881307,24923266,24905796,23405354,24025988]
if os.path.exists(IX): R={int(k):v for k,v in json.load(open(IX,encoding='utf-8')).items()}; Q=[]
for i in MUST:
    if i not in R:
        b=get(f'https://zenodo.org/api/records/{i}')
        if b: R[i]=json.loads(b)
        else: print('MISSING control record',i)
for q in Q:
    for p in (1,2,3,4):
        b=get('https://zenodo.org/api/records?'+urllib.parse.urlencode({'q':q+' AND publication_date:[2026-06-01 TO 2026-12-31]','size':25,'page':p,'sort':'mostrecent'}))
        if b is None: fail.append((q,p)); break
        h=json.loads(b)['hits']['hits']; [R.setdefault(x['id'],x) for x in h]; time.sleep(1.1)
        if len(h)<25: break
print('records',len(R),'failed queries',fail,'t %.0f'%(time.time()-T0),flush=True)
json.dump(R,open(IX,'w',encoding='utf-8'))
EXT=('.csv','.txt','.md','.tsv','.dat','.json','.tex','.html','.ecsv','.mrt'); jobs=[]
for i,x in R.items():
    for f in x.get('files',[]) or []:
        k=f['key'].lower(); 
        if (k.endswith(EXT) and f['size']<12e6) or (k.endswith('.zip') and f['size']<25e6): jobs.append((i,f['key'],f['size'],f['links']['self']))

def rank(i):
    if i in MUST: return 0
    m=R[i]['metadata']; t=(m['title']+' '+m.get('description','')).lower(); a=bool(re.search('eclips|binar|white dwarf|companion|transit',t)); b=bool(re.search('gaia|tess',t)); return 1 if a and b else 2 if a or b else 9
jobs=[j for j in jobs if rank(j[0])<9]; jobs.sort(key=lambda j:(rank(j[0]),j[2])); print('relevant files by rank',[sum(rank(j[0])==k for j in jobs) for k in (0,1,2)]); W={}
for r in I:
    if r['tic'] not in ('0',''): W[r['tic']]=r
    if r['gaia'] not in ('0',''): W[r['gaia']]=r
def text(j):
    i,k,s,u=j; fn=f'{C}/{i}_'+re.sub(r'[^\w.-]','_',k)[-80:]
    if os.path.exists(fn): b=open(fn,'rb').read()
    else:
        if time.time()-T0>BUD: return j,None
        b=get(u,2)
        if b is None: return j,None
        open(fn,'wb').write(b)
    if k.lower().endswith('.zip'):
        try: z=zipfile.ZipFile(io.BytesIO(b)); return j,'\n'.join(z.read(n).decode('utf-8','ignore') for n in z.namelist() if n.lower().endswith(EXT) and z.getinfo(n).file_size<12e6)
        except Exception: return j,None
    return j,b.decode('utf-8','ignore')
O=[]; miss=0
with ThreadPoolExecutor(5) as ex:
    for j,s in ex.map(text,jobs):
        if s is None: miss+=1; continue
        for w in set(re.findall(r'(?<!\d)\d{6,19}(?!\d)',s))&set(W):
            l=next((l for l in s.splitlines() if re.search(rf'(?<!\d){w}(?!\d)',l)),''); O.append(dict(set=W[w]['set'],gaia=W[w]['gaia'],tic=W[w]['tic'],record=j[0],date=R[j[0]]['metadata'].get('publication_date'),author=(R[j[0]]['metadata'].get('creators') or [{'name':''}])[0]['name'],title=R[j[0]]['metadata']['title'][:90],file=j[1],line=l[:200].replace('\t',' ')))
with open(sys.argv[3],'w',newline='',encoding='utf-8') as f: w=csv.DictWriter(f,['set','gaia','tic','record','date','author','title','file','line']); w.writeheader(); w.writerows(O)
print('control records with hits',sorted({o['record'] for o in O}&set(MUST))); print('files',len(jobs),'not read',miss,'hits',len(O),'t %.0f'%(time.time()-T0)); from collections import Counter,defaultdict; D=defaultdict(set); [D[o['set']].add(o['tic']) for o in O]; print({k:len(v) for k,v in D.items()})
for (a,t),n in Counter((o['author'],o['title']) for o in O).most_common(25): print(n,a,'|',t)
