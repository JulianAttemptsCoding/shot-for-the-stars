"""Compare T_eff from dip depth and from GALEX FUV using Bedard+2020 DA tables (Montreal), TESS band ~ Cousins I."""
import numpy as np,re,glob
rng=np.random.default_rng(3); N=20000
def tab(m):
    T={}
    for l in open(f'.moonshot-local/berg/M{m}').read().splitlines()[2:]:
        p=l.split()
        if len(p)<44 or p[0]=='Teff': 
            if T: break
            continue
        x=list(map(float,p)); 
        if x[0] in T: break
        T[x[0]]=(x[8],x[41],x[42])
    t=np.array(sorted(T)); return t,np.array([T[k] for k in t])
v=[(float(a),float(b)) for f in glob.glob('.moonshot-local/l[de]?.txt') for a,b in re.findall(r'if on target (-?\d+)\+-(\d+)',open(f).read())]
d,e=np.array(v).T; w=1/e**2; m=(d*w).sum()/w.sum(); s=(max(1,(((d-m)/e)**2).sum()/(len(d)-1))/w.sum())**.5; print('sectors',len(d),'target-only depth %.0f +- %.0f ppm (chi2/dof %.1f)'%(m,s,(((d-m)/e)**2).sum()/(len(d)-1)))
mu=5*np.log10(1000/rng.normal(3.4336,.02,N)/10); g=np.linspace(8000,40000,641)
for M in ('0.55','0.60','0.65'):
    t,X=tab(M); k=t>7000; I,F,U=[np.interp(g,t[k],X[k,j]) for j in range(3)]
    MT=11.467-mu+rng.normal(0,.03,N)-rng.uniform(0,.08,N)*1.9; dep=rng.normal(m,s,N)*1e-6; MW=MT-2.5*np.log10(dep/(1-dep)); Td=np.interp(-MW,-I,g)
    MF=17.655+rng.normal(0,.1,N)-mu-rng.uniform(0,.08,N)*8.; Tu=np.interp(-MF,-F,g); pr=1e6*10**(-.4*(np.interp(Tu,g,I)-MT))
    q=lambda x:'%.0f [%.0f, %.0f]'%tuple(np.percentile(x,[50,16,84])); print(M,'Msun: T(dip)',q(Td),'| T(FUV)',q(Tu),'| dip predicted from FUV',q(pr),'ppm | NUV of WD at T(FUV) %.1f'%(np.interp(np.median(Tu),g,U)+np.median(mu)))
