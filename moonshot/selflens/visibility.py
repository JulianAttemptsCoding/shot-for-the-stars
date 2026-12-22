"""TESS sectors in which a companion-in-front conjunction is predicted (within sector +-13 d). usage (venv python, worktree root): visibility.py SB1|ALL|BACK ; writes selflens/plan_*.csv"""
import sys,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
from concurrent.futures import ProcessPoolExecutor
import tess_stars2px as T
from tess_stars2px import tess_stars2px_function_entry as t2p
CTRL=[4763604543604790272,5213080743808714112]
sc=T.TESS_Spacecraft_Pointing_Data(); MID={int(s):float(m)-2457000 for s,m in zip(sc.sectors,sc.midtimes)}
def job(a):
    i,ra,de,P,T0,s,T14=a; o=t2p(np.arange(len(i)),ra,de); r=[]
    for k,sec in zip(o[0],o[3]):
        k,sec=int(k),int(sec)
        if sec<1 or sec>106 or sec not in MID: continue
        n=round((MID[sec]-T0[k])/P[k]); tc=T0[k]+n*P[k]; L=[tc+j*P[k] for j in (-1,0,1) if abs(tc+j*P[k]-MID[sec])<12.5]
        if L: r.append((i[k],sec,round(min(L,key=lambda x:abs(x-MID[sec])),3)))
    return r
if __name__=='__main__':
    k=sys.argv[1]; d=pd.read_csv('moonshot/selflens/targets_back.csv' if k=='BACK' else 'moonshot/selflens/targets_front.csv' if k=='FRONTALL' else 'moonshot/selflens/targets.csv')
    if k=='BACK': d['Tfront']=d.Tback
    c=d[d.source_id.isin(CTRL)]; print('controls in target list:',c[['source_id','solution_type','period','m2min','net_ppm','sT','Tfront']].round(3).to_string())
    s=d[(d.solution_type.str.startswith('SB1') if k=='SB1' else True)&(d.sT<1.5)]; s=pd.concat([s,c]).drop_duplicates('source_id'); n=len(s); J=[]
    for q in np.array_split(np.arange(n),24): z=s.iloc[q]; J.append((z.source_id.values,z.ra.values,z.dec.values,z.period.values,z.Tfront.values,z.sT.values,z.T14_h.values))
    with ProcessPoolExecutor(4) as ex: R=[x for r in ex.map(job,J) for x in r]
    p=pd.DataFrame(R,columns=['source_id','sector','tc']); p.to_csv(f'moonshot/selflens/plan_{k}.csv',index=False); w=s[s.source_id.isin(p.source_id)]; open(f'.moonshot-local/sl_{k}_ids.txt','w').write(','.join(map(str,w.source_id))); print(k,'targets',n,'with a predicted conjunction in TESS',len(w),'star-sectors',len(p),'expected transits if all WD %.1f'%w.ptr.sum())
