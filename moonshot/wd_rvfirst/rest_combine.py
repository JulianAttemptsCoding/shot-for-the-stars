import sys,glob,pandas as pd
d=pd.concat([pd.read_csv(f) for f in glob.glob('../../.moonshot-local/restp*_*.csv')]).drop_duplicates('source_id'); t=pd.read_csv('targets_wide.csv').set_index('source_id'); d['bp_rp']=d.source_id.map(t.bp_rp); d.to_csv('search_results_rest.csv',index=False)
S=lambda a,b:d[(d[a+'_z']>5)&(d[a+'_ppm']>100)&(d[b+'_ppm']<.35*d[a+'_ppm'])]; q=d[d.best_ppm>1e4]
print('searched',len(d),'usable',d.loo_z.notna().sum(),'| >1% dips',len(q),'front',round((q.best_phase.abs()<.08).mean(),2),'behind',((q.best_phase.abs()-.5).abs()<.08).sum(),'| behind hits',len(S('loo','floo')),'false',len(S('q1','q3')),len(S('q3','q1')))
w=S('loo','floo').copy(); w['at']=(w.best_phase.abs()-.5).abs()<.08; pd.set_option('display.width',250)
print(w.sort_values(['at','loo_z'],ascending=False)[['source_id','G','bp_rp','P','m2min','M1','rms_ppm','nev','loo_ppm','loo_z','floo_ppm','q1_ppm','q3_ppm','best_ppm','best_phase']].round(2).head(30).to_string(index=False))
