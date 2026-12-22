"""Bedard+2020 / Montreal DA cooling-table magnitudes. Columns are located from the header, not hard-coded.
Header names after 'log g' (one name, two tokens): I = Cousins I; second g,r,i,z,(y) block = Pan-STARRS."""
import numpy as np
def table(mass='0.60',path='.moonshot-local/berg/M'):
    L=open(path+mass).read().splitlines(); h=next(l for l in L if 'Teff' in l).replace('log g','logg').split(); y=h.index('y')
    col=dict(I=h.index('I'),V=h.index('V'),g=y-4,r=y-3,i=y-2,z=y-1,FUV=h.index('FUV'),NUV=h.index('NUV')); assert [h[col[k]] for k in ('g','r','i','z')]==['g','r','i','z']; X={}
    for l in L[2:]:
        q=l.split()
        if q and q[0]=='Teff': break           # only the first (pure-H) block
        if len(q)==len(h): q=list(map(float,q)); X[q[0]]=[q[col[k]] for k in ('I','V','g','r','i','z','FUV','NUV')]
    T=np.array(sorted(X)); A=np.array([X[t] for t in T]); return T,{k:A[:,j] for j,k in enumerate(('I','V','g','r','i','z','FUV','NUV'))}
if __name__=='__main__':
    T,X=table(); i=list(T).index(15000.); print({k:float(v[i]) for k,v in X.items()},'expect FUV 11.149, NUV 11.231, g 11.150, z 11.936')
