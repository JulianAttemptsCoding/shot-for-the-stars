import sys, pandas as pd, numpy as np
L='../../.moonshot-local/'; d=pd.concat([pd.read_csv(L+f'wdr{k}.csv') for k in range(4)]); d.to_csv(sys.argv[1] if len(sys.argv)>1 else 'search_results.csv',index=False)
sel=lambda a,b:d[(d[a+'_z']>5)&d[a+'_ppm'].between(100,5000)&(d[b+'_ppm']<.35*d[a+'_ppm'])&(d.best_ppm<10000)]
print('searched',len(d),'usable',d.loo_z.notna().sum()); q=d[d.best_ppm>10000]
print('>1% dips',len(q),'front',round((q.best_phase.abs()<.08).mean(),3),'behind',((q.best_phase.abs()-.5).abs()<.08).sum())
w=sel('loo','floo').sort_values('loo_z',ascending=False); print('behind hits',len(w),'| false alarms .25/.75:',len(sel('q1','q3')),len(sel('q3','q1')))
pd.set_option('display.width',230); print(w[['source_id','G','P','m2min','M1','rms_ppm','nev','loo_ppm','loo_z','floo_ppm','floo_z','q1_ppm','q3_ppm','best_ppm','best_phase']].round(2).to_string(index=False))
print('deep dips at BEHIND:'); print(q[(q.best_phase.abs()-.5).abs()<.08][['source_id','G','P','m2min','M1','nev','loo_ppm','loo_z','floo_ppm','best_ppm','best_phase']].round(2).to_string(index=False))
