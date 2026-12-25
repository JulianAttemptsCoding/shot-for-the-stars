"""White-dwarf temperature from the depth (Bedard+2020 Montreal DA/DB tables, Gaia DR4 parallax), with a Monte Carlo error budget, the UV cross-check of TIC 238067278,
the expected crossing time of a tiny body, the net signal at the opposite phase, and how far normal stars are excluded. Bands: TESS and Kepler curves from the SVO service.
The tables have no TESS or Kepler magnitudes: fluxes are integrated over the real filter curve from the tabulated g,r,i,z,y (AB) magnitudes, for the white dwarf and for the host."""
import sys,os,io,pickle; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np,pandas as pd,requests,warnings; warnings.filterwarnings('ignore')
from phot_config import BERG,SCR,QA
def tab(m,block=0):
    L=open(BERG+'M'+m).read().splitlines(); h=next(l for l in L if 'Teff' in l).replace('log g','logg').split(); y=h.index('y'); hd=[i for i,l in enumerate(L) if l.split()[:1]==['Teff']]; a=hd[block]; b=hd[block+1] if len(hd)>block+1 else len(L); R=[]
    for l in L[a+1:b]:
        q=l.split()
        if len(q)==len(h):
            try: R.append(list(map(float,q)))
            except ValueError: pass
    R=np.array(R); R=R[np.argsort(R[:,0])]; c={'Teff':0,'logg':1,'I':h.index('I'),'g':y-4,'r':y-3,'i':y-2,'z':y-1,'y':y,'FUV':h.index('FUV'),'NUV':h.index('NUV')}; return {k:R[:,v] for k,v in c.items()},h
def filt(i):
    f=f'{SCR}/{i.replace("/","_")}.csv'
    if not os.path.exists(f):
        import astropy.io.votable as V; t=V.parse(io.BytesIO(requests.get('http://svo2.cab.inta-csic.es/theory/fps3/fps.php',params={'ID':i},timeout=60).content)); a=t.get_first_table().to_table(); pd.DataFrame({'w':np.array(a['Wavelength'],float),'t':np.array(a['Transmission'],float)}).to_csv(f,index=False)
        z={p.name:p.value for p in t.get_first_table().params}; open(f+'.zp','w').write(str(z.get('ZeroPoint')))
    d=pd.read_csv(f); return d.w.values,d.t.values,float(open(f+'.zp').read())
PIV={b:filt('PAN-STARRS/PS1.'+b) for b in 'grizy'}; piv=np.array([np.sqrt(np.trapezoid(t*w,w)/np.trapezoid(t/w,w)) for w,t,_ in PIV.values()])
def synth(band,mags):   # AB magnitude in a wide band from g,r,i,z,y AB magnitudes: log-linear interpolation of f_nu in ln(wavelength), photon weighting
    w,t,_=filt(band); fn=-.4*np.array(mags); lw=np.log(w); f=10**np.interp(lw,np.log(piv),fn); return -2.5*np.log10(np.trapezoid(f*t/w,w)/np.trapezoid(t/w,w))
T_ZP=filt('TESS/TESS.Red')[2]; VEGA2AB=-2.5*np.log10(T_ZP/3631.)
rng=np.random.default_rng(4); N=20000
DEP=dict(a.split('=') for a in sys.argv[1:] if '=' in a)   # name=depth:err
MR={}
for m in ('0.55','0.60','0.65'):
    x,_=tab(m); MR[m]=x
def R_of(m,T):   # radius from the table's log g: R = sqrt(G M/g)
    x=MR[m]; lg=np.interp(T,x['Teff'],x['logg']); return np.sqrt(float(m)*1.3271244e26/10**lg)/6.957e10
def temp(name,band,mhost_ab,ehost,plx,eplx,dep,ed,masses=('0.55','0.60','0.65'),av=0.,rng_T=(2500,60000),wr=None,scale=None):
    g=np.geomspace(*rng_T,700); out={}
    for blk,at in ((0,'DA'),(1,'DB')):
        for m in masses:
            try: x,_=tab(m,blk)
            except Exception: continue
            k=(x['Teff']>=rng_T[0])&(x['Teff']<=rng_T[1]); M=np.array([synth(band,[x[b][i] for b in 'grizy']) for i in np.where(k)[0]]); Mg=np.interp(g,x['Teff'][k],M); mono=np.minimum.accumulate(Mg)
            D=np.clip(rng.normal(dep,ed,N),30,None)*1e-6; mu=5*np.log10(100/rng.normal(plx,eplx,N)); W=mhost_ab+rng.normal(0,ehost,N)-2.5*np.log10(D/(1-D))-mu-av+rng.normal(0,.03,N)+(scale or 0); T_=np.interp(-W,-mono,g); q=np.percentile(T_,[16,50,84,2.5,97.5]); out[(at,m)]=q; print(f'  {name} {at} {m} Msun: T {q[1]:.0f} (68%: {q[0]:.0f}-{q[2]:.0f}; 95%: {q[3]:.0f}-{q[4]:.0f}) K, R {R_of(m,q[1]):.4f} Rsun, M_band(AB) {np.median(W):.2f}')
    return out
if __name__=='__main__':
    print('TESS Vega->AB offset %.3f'%VEGA2AB); x=MR['0.60']; j=np.argmin(abs(x['Teff']-18000)); t18=synth('TESS/TESS.Red',[x[b][j] for b in 'grizy']); print('DA 0.60 at 18,000 K: T(Vega) %.3f, Cousins I %.3f, T-I %.3f'%(t18-VEGA2AB,x['I'][j],t18-VEGA2AB-x['I'][j])); j=np.argmin(abs(x['Teff']-4500)); t45=synth('TESS/TESS.Red',[x[b][j] for b in 'grizy']); print('DA 0.60 at 4,500 K: T-I %.3f'%(t45-VEGA2AB-x['I'][j]))
    G={k:pd.read_csv(f'{SCR}/gaia_{k}.csv').iloc[0] for k in ('TIC-238067278','Kepler-1541','CTOI-290048573')}; f=lambda s:tuple(map(float,DEP[s].split(':')))
    p=G['TIC-238067278']; d=f('TIC'); print('TIC 238067278 depth',d); r1=temp('TIC','TESS/TESS.Red',11.4668+VEGA2AB,.02,p.parallax,p.parallax_error,*d,av=.05)
    mu=5*np.log10(100/p.parallax); print('   UV: observed FUV 17.66+-0.05')
    for m in MR:
        x=MR[m]; T_=r1[('DA',m)]; print(f'   {m}: dip T {T_[1]:.0f} predicts FUV {np.interp(T_[1],x["Teff"],x["FUV"])+mu:.2f} (95%: {np.interp(T_[4],x["Teff"],x["FUV"])+mu:.2f}..{np.interp(T_[3],x["Teff"],x["FUV"])+mu:.2f}) without extinction; T from FUV with E(B-V) 0/.03/.06: '+' / '.join(f'{np.interp(-(17.66-mu-a),-x["FUV"][x["Teff"]>8000],x["Teff"][x["Teff"]>8000]):.0f}' for a in (0,.24,.48)))
    p=G['CTOI-290048573']; d=f('CTOI'); print('CTOI 290048573 depth',d); temp('CTOI','TESS/TESS.Red',12.6799+VEGA2AB,.02,p.parallax,p.parallax_error,*d,rng_T=(2600,20000))
    p=G['Kepler-1541']; d=f('K1541'); r=requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params={'-source':'II/349/ps1','-c':'283.787099 +48.029604','-c.rs':'2','-out':'gmag,rmag,imag,zmag,ymag'},timeout=60).text; L=[l for l in r.splitlines() if l and l[0]!='#']; ps=[float(v) for v in L[3].split('\t')]; kp=synth('Kepler/Kepler.K',ps); print('Kepler-1541 PS1 grizy',ps,'-> Kp(AB) %.3f (KIC 13.801)'%kp,'depth',d); temp('K1541','Kepler/Kepler.K',kp,.03,p.parallax,p.parallax_error,*d,av=.1,rng_T=(2600,20000))
