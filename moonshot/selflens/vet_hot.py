"""For shallow, repeatable companion-behind dips: (1) deepest dip anywhere outside the behind events in ALL downloaded data, (2) DA temperature needed for the depth and the FUV/NUV it predicts vs GALEX."""
import sys,ast,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore'); sys.path.insert(0,'moonshot/wd_rvfirst'); from da_models import table
from concurrent.futures import ThreadPoolExecutor
D=pd.read_csv('moonshot/selflens/classified.csv').set_index('source_id'); T=pd.read_csv('moonshot/selflens/targets_back.csv').set_index('source_id'); I=[]
for g,r in D.iterrows():
    a=np.array(ast.literal_eval(r.back_all)) if isinstance(r.back_all,str) else np.array([]); 
    if len(a)>1 and a.min()>.6*np.median(a) and np.median(a)<16000 and r.kind!='EB (deep front)': I.append(g)
def gal(g):
    from astroquery.mast import Catalogs
    try: x=Catalogs.query_region(f'{T.ra[g]} {T.dec[g]}',radius=.0014,catalog='Galex'); return [(str(q['fuv_mag']),str(q['nuv_mag'])) for q in x]
    except Exception as e: return type(e).__name__
with ThreadPoolExecutor(4) as ex: U=dict(zip(I,ex.map(gal,I)))
tt,X=table('0.60'); gr=np.linspace(6000,100000,4000); gr=gr[gr<=tt.max()]; MI=np.interp(gr,tt,X['I'])
for g in I:
    r,t=D.loc[g],T.loc[g]; mu=5*np.log10(1000/t.parallax)-5; m1=r.G-mu-.45-.35*(r.bp_rp-.8); need=m1-2.5*np.log10(r.back*1e-6); k=abs(MI-need).argmin(); hot=need<MI.min(); best=(0,)
    for c in ('back','front'):
        try: z=np.load(f'{ ".moonshot-local/sl_"+c}/{g}.npz')
        except Exception: continue
        W=max(t.T14_h/24*.85,.12)
        for s in np.unique(z['sec']):
            q=z['sec']==s; x,f=z['t'][q],z['f'][q]
            for tc in np.arange(x[0]+W,x[-1]-W,1/12):
                ph=((tc-t.Tback-r['shift']+t.period/2)%t.period)-t.period/2
                if abs(ph)<2.5*W+.15: continue
                i=abs(x-tc)<.42*W; b=(abs(x-tc)>.65*W)&(abs(x-tc)<2*W)
                if i.sum()<.6*.84*W*144 or (b&(x<tc)).sum()<5 or (b&(x>tc)).sum()<5: continue
                p=np.polyfit(x[b]-tc,f[b],1); y=1e6*(1-np.mean(f[i]/np.polyval(p,x[i]-tc)))
                if y>best[0]: best=(y,((tc-t.Tfront-r['shift']+t.period/2)%t.period)-t.period/2,s)
    print(g,f'G {r.G:.2f} P {r.P:.2f} e {r.e:.2f} rho {r.rho:.2f} m2 {r.m2:.2f} | back {r.back_all} | front {r.front:.0f} (n {r.nfront}) | deepest elsewhere {best[0]:.0f} ppm at {best[1] if len(best)>1 else 0:.2f} d from front | WD needs M_I {need:.1f}',('hotter than any model' if hot else f'T {gr[k]:.0f} K -> FUV {np.interp(gr[k],tt,X["FUV"])+mu:.1f} NUV {np.interp(gr[k],tt,X["NUV"])+mu:.1f}'),'| GALEX',U[g])
