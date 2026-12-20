from pathlib import Path
import pandas as pd,numpy as np
root=Path(__file__).resolve().parent
allrows=[]
for label,d in [('first',root),('fresh',root/'replicate')]:
 s=pd.read_csv(d/'prior_screen.csv',dtype={'source1':str,'source2':str})
 results=pd.concat([pd.read_csv(p,dtype={'star':str}) for p in (d/'blind').glob('*.csv')]).set_index('star')
 for r in s.itertuples():
  f=d/'epochs'/f'p{r.row:02d}.csv'
  if f.exists():v=pd.read_csv(f,dtype={'source_id':str})
  for sid,p,q in [(r.source1,r.p1,r.p2),(r.source2,r.p2,r.p1)]:
   row=dict(sample=label,pair=r.row,source=sid,expected=p,status='missing')
   if sid in results.index:
    t=results.loc[sid]
    row.update(n=t.n,status='short')
    if t.n>=12:
     tt=v[v.source_id==sid].obs_time_rv
     gap=abs(1/t.period-1/p)
     scale=1.5/np.ptp(tt)
     row.update(peak=t.period,shuffle=t.p_emp,partner=abs(1/t.period-1/q)<scale,annual=abs(gap-1/365.25)<scale,status='weak' if t.p_emp>.01 else ('pass' if gap<scale else 'alias'))
   allrows.append(row)
df=pd.DataFrame(allrows)
df.to_csv(root/'all_blind.csv',index=False)
for k,x in df.groupby('sample'):
 print(k,x.status.value_counts().to_dict(),x.loc[x.status=='pass'].groupby('pair').size().loc[lambda a:a==2].index.tolist(),x.partner.eq(True).sum(),x.loc[x.status=='alias','annual'].eq(True).sum())
