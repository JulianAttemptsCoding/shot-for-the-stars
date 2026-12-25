"""Fetch competing records/papers (text, csv, pdf, zip members up to 40 MB) and grep them for every star named in the papers. Files are only read as data."""
import requests,sys,re,io,zipfile,html,pandas as pd,fitz
from concurrent.futures import ThreadPoolExecutor
ids={'TOI-5761':['TOI-5761','TOI 5761','428703516','548058859427458688'],'TOI-5307':['TOI-5307','TOI 5307','2581395161599229952'],'TOI-6493':['TOI-6493','TOI 6493','5505926113861515392'],'CTOI 290048573':['290048573','6803255276634099456','LP 873-25'],'TIC 238067278':['238067278','5504808387274770944'],'Kepler-1541':['Kepler-1541','KOI-4024','4024.01']}
m=pd.read_csv('moonshot/selflens/front_final.csv'); f8=set(pd.read_csv('moonshot/selflens/final_mr.csv').source_id)
for r in m[~m.listed_elsewhere].itertuples(): ids[('N4 ' if r.source_id in f8 else 'un ')+str(r.source_id)]=[str(r.source_id),str(int(r.tic))]
ids['N4 1432286209266157696']=['1432286209266157696','198362901']
import re as _r
extra=pd.read_csv('moonshot/priorart/simbad.csv')
def txt(n,b):
    try:
        if n.lower().endswith('.pdf'): return [(n,' '.join(p.get_text() for p in fitz.open(stream=b,filetype='pdf')))]
        if n.lower().endswith('.zip'):
            z=zipfile.ZipFile(io.BytesIO(b)); return [x for i in z.infolist() if i.file_size<40e6 and not i.filename.lower().endswith(('.png','.jpg','.fits','.npy','.npz','.zip')) for x in txt(n+'!'+i.filename,z.read(i))]
        return [(n,b.decode('utf-8','ignore'))]
    except Exception as e: return [(n+' UNREADABLE','')]
def rec(i):
    out=[]
    try:
        if '.' in i: out=txt('arxiv.pdf',requests.get('https://arxiv.org/pdf/'+i,timeout=60).content); t='arXiv '+i; d=''
        else:
            j=requests.get(f'https://zenodo.org/api/records/{i}',timeout=40).json(); t=f"{i} {j['metadata']['creators'][0]['name']}: {j['metadata']['title']}"; d=re.sub(r'\s+',' ',html.unescape(re.sub('<[^>]+>',' ',j['metadata'].get('description','')))); out=[('desc',d)]
            for f in j.get('files',[]):
                if f['size']<40e6 and not f['key'].lower().endswith(('.png','.jpg','.fits','.npy','.npz','.gz','.tar')): out+=txt(f['key'],requests.get(f['links']['self'],timeout=60).content)
                else: out.append((f['key']+' SKIPPED',''))
        H=[]
        for n,x in out:
            for k,a in ids.items():
                for s in a:
                    p=re.search(r'(?<![0-9.])'+re.escape(s)+r'(?![0-9])',x)
                    if p: H.append((k,n,re.sub(r'\s+',' ',x[max(0,p.start()-120):p.end()+200]))); break
        return i,t,d,len(out),sum(len(x) for _,x in out),[n for n,x in out if not x],H
    except Exception as e: return i,'FAILED '+repr(e)[:150],'',0,0,[],[]
if __name__=='__main__':
    with ThreadPoolExecutor(5) as ex: R=list(ex.map(rec,sys.argv[1:]))
    for i,t,d,n,c,bad,H in R:
        print('=='*3,t,'| files',n,'chars',c,'| not read',bad[:6]); 
        if i in ('25245690','25228568'): print('   DESC',d[:3000])
        for h in H[:14]: print('   HIT',*h)
