"""Blind dip scan: deepest 5-hour box dips in every sector and pipeline, after a 1.6-day running median. No ephemeris is used."""
import sys,os,numpy as np,pandas as pd,warnings; warnings.filterwarnings('ignore')
from astropy.io import fits; from scipy.ndimage import median_filter
def load(f,kind):
    d=fits.open(f)[1].data; t=np.array(d['TIME'],float); x=np.array(d['PDCSAP_FLUX' if kind=='PDC' and 'PDCSAP_FLUX' in d.names else 'SAP_FLUX'],float); ok=np.isfinite(t*x)&(d['QUALITY']==0)&(x>0); return t[ok],x[ok]/np.median(x[ok])
if __name__=='__main__':
    L=pd.read_csv(sys.argv[1]+'/products.csv'); L=L[L.file.str.endswith(('lc.fits','llc.fits'))]
    for tic in [int(a) for a in sys.argv[2].split(',')]:
        for r in L[L.tic==tic].itertuples():
            t,x=load(sys.argv[1]+'/'+r.file,'SAP'); b=np.floor(t*48).astype(int); u,i=np.unique(b,return_inverse=True); n=np.bincount(i); T=np.bincount(i,t)/n; F=np.bincount(i,x)/n
            m=median_filter(F,77,mode='nearest'); y=F/m-1; s=1.48*np.median(np.abs(y-np.median(y))); k=[(np.sum(np.abs(T-c)<.1),y[np.abs(T-c)<.1].mean()) for c in T]; D=np.array([a[1] if a[0]>=6 else 0 for a in k]); o=[]
            for _ in range(2):
                j=np.argmin(D); o.append(f'{T[j]:.2f} {-D[j]*1e6:.0f}ppm {-D[j]/s*3.1:.0f}s'); D[np.abs(T-T[j])<.6]=0
            print(tic,r.sequence_number,r.provenance_name,f'{t[0]:.1f}-{t[-1]:.1f}',' | '.join(o))
