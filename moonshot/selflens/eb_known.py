import pandas as pd,ast,numpy as np,subprocess,re
from concurrent.futures import ThreadPoolExecutor
D=pd.read_csv('moonshot/selflens/classified.csv').set_index('source_id'); T=pd.read_csv('moonshot/selflens/targets_back.csv').set_index('source_id'); I=[]
for g,r in D.iterrows():
    a=np.array(ast.literal_eval(r.back_all)) if isinstance(r.back_all,str) else np.array([])
    if len(a) and a.max()>0 and (r.kind=='EB (deep front)' or (len(a)>1 and a.min()>.6*np.median(a) and np.median(a)>5*(r.rms if r.rms==r.rms else 1e3)/5)): I.append(g)
def q(g):
    s=subprocess.run(['python','moonshot/tools/eb_catalogs.py',str(T.ra[g]),str(T.dec[g])],capture_output=True,text=True).stdout; return g,re.findall(r'(\S+): control .*?-> (\d+) rows \| target -> (\d+) rows',s)
with ThreadPoolExecutor(8) as ex: R=list(ex.map(q,I))
o=pd.DataFrame([dict(source_id=g,ctrl_ok=len(x)==5 and all(int(c) for _,c,_ in x),**{n:int(t) for n,_,t in x}) for g,x in R]).set_index('source_id'); c=[k for k in o if k!='ctrl_ok']; o['known']=(o[c].fillna(0)>0).any(axis=1); o=o.join(D[['G','P','e','M1','m2','kind','back','front']]); o.to_csv('moonshot/selflens/eb_known.csv'); print(len(o),'EBs; all catalogue controls ok for',int(o.ctrl_ok.sum()),'| matches by catalogue',{k:int((o[k]>0).sum()) for k in c},'| in none:',int((~o.known&o.ctrl_ok).sum())); print(o[~o.known&o.ctrl_ok].P.describe().round(1).to_dict())
