"""Summarise allsec.py outputs: a system passes if it has >=2 front dips with consistent depth on a common period (or one with z>60), few unrelated dips of similar depth, and dimming on target."""
import sys,re,glob,numpy as np,pandas as pd
T=pd.read_csv('moonshot/selflens/targets_front.csv').set_index('source_id'); o=[]
for f in glob.glob(sys.argv[1]+'/*.txt'):
    g=int(re.findall(r'(\d+)\.txt',f)[0]); s=open(f,encoding='utf-8',errors='ignore').read(); r=T.loc[g]; E=[(a,int(b),float(t),float(d),float(z),float(w),float(p),float(q)) for a,b,t,d,z,w,p,q in re.findall(r'(SPOC|QLP) S(\d+) t ([\d.]+) depth (\d+) ppm z (\d+) FWHM ([\d.]+) h \| from front ([-+][\d.]+) d, from behind ([-+][\d.]+) d',s)]; U=[]
    for e in sorted(E,key=lambda e:e[0]!='SPOC'):
        if not any(abs(e[2]-u[2])<.4 for u in U): U.append(e)
    if not U: o.append(dict(source_id=g,verdict='no dips')); continue
    tol=max(3.5*r.sT,.7); F=sorted([u for u in U if abs(u[6])<tol],key=lambda u:-u[3]); md=F[0][3] if F else 0; F=[u for u in F if u[3]>.6*md]; B=[u for u in U if abs(u[7])<tol+1 and u not in F]; X=[u for u in U if u not in F and u not in B and u[3]>.4*md]; t=np.array([u[2] for u in F]); P=np.nan; sc=np.nan
    if len(t)>1:
        k=np.round((t-t[0])/r.period); 
        if len(set(k))>1: P,c=np.polyfit(k,t,1); sc=24*np.std(t-P*k-c) if len(set(k))>2 else np.nan
    cen=[float(x) for x in re.findall(r'dimming centroid (\d+)"',s)]; ok=(len(F)>1 or (F and F[0][4]>60)) and len(X)<=max(1,len(F)//2) and (np.nanmedian(cen) if cen else 99)<12 and (np.isnan(P) or abs(P-r.period)<4*r.period_error+.01)
    o.append(dict(source_id=g,G=r.phot_g_mean_mag,Pgaia=r.period,Ptess=P,scat_h=sc,e=r.eccentricity,M1=r.mass_flame,R1=r.radius_flame,m2=r.m2min,nF=len(F),depthF=np.median([u[3] for u in F])/1e3 if F else np.nan,zF=max([u[4] for u in F],default=0),fwhm=np.median([u[5] for u in F]) if F else np.nan,nB=len(B),depthB=np.median([u[3] for u in B])/1e3 if B else np.nan,nother=len(X),cen=np.median(cen) if cen else np.nan,verdict='PASS' if ok else 'fail'))
d=pd.DataFrame(o).sort_values(['verdict','m2']); d.to_csv(sys.argv[2],index=False); pd.set_option('display.width',230); print(d.verdict.value_counts().to_dict()); print(d.round(2).to_string(index=False))
