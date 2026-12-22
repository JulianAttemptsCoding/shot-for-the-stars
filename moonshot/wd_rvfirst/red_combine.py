import pandas as pd
L='../../.moonshot-local/'; R=lambda i:pd.concat([pd.read_csv(L+f'red{k}.i{i}') for k in range(4)])
d=R(0); t=pd.read_csv('targets_red.csv').set_index('source_id'); d['bp_rp']=d.source_id.map(t.bp_rp); d['MG']=d.source_id.map(t.MG); d.to_csv('search_results_red.csv',index=False)
S=lambda d,a,b:d[(d[a+'_z']>5)&(d[a+'_ppm']>150)&(d[b+'_ppm']<.35*d[a+'_ppm'])]
q=d[d.best_ppm>10000]; print('searched',len(d),'usable',d.loo_z.notna().sum(),'| >1% dips',len(q),'front',round((q.best_phase.abs()<.08).mean(),2),'behind',((q.best_phase.abs()-.5).abs()<.08).sum(),'| behind hits',len(S(d,'loo','floo')),'false',len(S(d,'q1','q3')),len(S(d,'q3','q1')))
i=R(3000); u=i[i.loo_z.notna()&(i.best_ppm<1e4)]; print('3000 ppm recovery',round(len(S(u,'loo','floo'))/len(u),2),'of',len(u))
pd.set_option('display.width',250); c=['source_id','G','bp_rp','MG','P','m2min','M1','rms_ppm','nev','loo_ppm','loo_z','floo_ppm','floo_z','q1_ppm','q3_ppm','best_ppm','best_phase']
print(S(d,'loo','floo').sort_values('loo_z',ascending=False)[c].round(2).head(25).to_string(index=False)); print('deepest dip at behind:'); print(q[(q.best_phase.abs()-.5).abs()<.08][c].round(2).head(15).to_string(index=False))
