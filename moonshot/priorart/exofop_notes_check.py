"""Print ExoFOP observer notes that bear on the companion's mass (spectroscopy, RV, time-series, target comments). usage: exofop_notes_check.py TOI ..."""
import sys,json,re,urllib.request,time,os
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
t=pd.read_csv('moonshot/gaia_transits/data/toi.txt',sep='|',low_memory=False)
def get(n):
    x=t[t.TOI==float(n+'.01')].iloc[0]; tic=int(x['TIC ID']); f=f'.moonshot-local/exofop/{tic}.json'
    for k in range(3):
        try:
            if not os.path.exists(f): b=urllib.request.urlopen(f'https://exofop.ipac.caltech.edu/tess/target.php?id={tic}&json',timeout=50).read(); json.loads(b); open(f,'wb').write(b)
            return n,tic,json.load(open(f,encoding='utf-8')),x
        except Exception as e: err=e; time.sleep(3)
    return n,tic,None,x
def walk(o,p=''):
    if isinstance(o,dict):
        for k,v in o.items(): yield from walk(v,p+'/'+k)
    elif isinstance(o,list):
        for v in o: yield from walk(v,p)
    elif isinstance(o,str) and len(o)>12: yield p,o
with ThreadPoolExecutor(4) as ex:
    for n,tic,j,x in ex.map(get,sys.argv[1:]):
        print(f'## TOI-{n} TIC {tic} | TOI comment: {x.get("Comments")} | disp {x.get("TFOPWG Disposition")}')
        if j is None: print('   FAILED'); continue
        s=set()
        for p,o in walk(j):
            if re.search(r'note|comment|remark',p,re.I) or re.search(r'orbit|km/s|velocity|brown|SB1|stellar|mass|MJ',o): s.add((p,' '.join(o.split())[:330]))
        for p,o in sorted(s): print('   ',p[-45:],'|',o)
