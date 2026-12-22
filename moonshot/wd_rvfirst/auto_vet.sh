#!/bin/bash
# usage (from worktree root): auto_vet.sh sid1 sid2 ...   RV ephemeris -> raw all-sector local-baseline dip test at both conjunctions
L=.moonshot-local; mkdir -p $L/uvrv
cat > $L/eph.py <<'PY'
import sys,os,io,zipfile,requests,numpy as np,pandas as pd
S=int(sys.argv[1]); fn=f'.moonshot-local/uvrv/{S}.csv'; r=pd.read_csv('moonshot/wd_rvfirst/targets_wide.csv').set_index('source_id').loc[S]
if not os.path.exists(fn):
    c=requests.post('https://gea.esac.esa.int/data-server/data',data={'RETRIEVAL_TYPE':'EPOCH_PARAMETERS_RVS_SINGLE','ID':f'Gaia DR4 {S}','FORMAT':'csv','RELEASE':'Gaia DR4','DATA_STRUCTURE':'DATAMODEL_STANDARD'},timeout=100).content
    if c[:2]==b'PK': z=zipfile.ZipFile(io.BytesIO(c)); c=z.read(z.namelist()[0])
    open(fn,'wb').write(c)
d=pd.read_csv(fn,comment='#'); d=d[d.radial_velocity.notna()&(d.radial_velocity_error>0)&(d.rv_validity_flag.astype(str).str.lower()=='true')&(d.rv_outlier_condition.fillna(0)==0)]
t=d.obs_time_rv.values+2455197.5-2457000; v=d.radial_velocity.values; s=d.radial_velocity_error.values; b=None
for P in r.period+np.linspace(-5,5,201)*r.period_error:
    x=2*np.pi*(t-t.mean())/P; A=np.c_[np.ones(len(t)),np.sin(x),np.cos(x)]; c=np.linalg.lstsq(A/s[:,None],v/s,rcond=None)[0]; q=(((v-A@c)/s)**2).sum()
    if b is None or q<b[0]: b=(q,P,c)
q,P,c=b; tb=t.mean()-np.arctan2(c[2],c[1])/2/np.pi*P
import glob; m=pd.concat([pd.read_csv(f) for f in glob.glob('.moonshot-local/*/ticmap.csv')]).drop_duplicates('gaia').set_index('gaia').tic[S]
f=glob.glob(f'.moonshot-local/*/{S}.npy'); w=P/np.pi*r.radius_flame/(215.03*((r.mass_flame+r.m2min)*(P/365.25)**2)**(1/3)); T,F=np.load(max(f,key=os.path.getsize)); k=np.isfinite(F); T,F=T[k],F[k]
# refine the time of the dip within +-0.06 P of the RV conjunction on the light curve
B=max(((F[abs((T-tb-o+P/2)%P-P/2)<w*2].mean()-F[abs((T-tb-o+P/2)%P-P/2)<w/2].mean(),o) for o in np.arange(-.06*P,.06*P,w/8)),key=lambda z:z[0] if np.isfinite(z[0]) else -9)
g=np.arange(0,1,.02); y=np.array([1e6*(np.median(F)-F[abs((T-tb-a*P+P/2)%P-P/2)<w/2].mean()) for a in g]); print(P,tb+B[1],m); print('chi2r %.2f shift %.2f h; phase map from RV-behind (0): '%(q/(len(t)-4),B[1]*24),[(round(float(g[i]),2),int(y[i])) for i in np.argsort(-np.nan_to_num(y))[:5]],file=sys.stderr)
PY
for S in "$@"; do ( python $L/eph.py $S > $L/e_$S.txt 2> $L/e_$S.err; read P T TIC < $L/e_$S.txt; { echo "== $S P $P TIC $TIC"; tail -n 1 $L/e_$S.err | cut -c1-260; timeout 150 python moonshot/wd_rvfirst/local_dip.py moonshot/wd_rvfirst/targets_wide.csv $S $P $T $TIC 2>&1 | grep -v "profile" | cut -c1-260; } > $L/av_$S.txt ) & done; wait
for S in "$@"; do cat $L/av_$S.txt; done
