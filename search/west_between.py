"""Compare colour scatter around a line fit only to the original bright seeds."""
from west import root,folder
from six_vizier import tables
import pandas as pd
import io
from astropy.coordinates import SkyCoord
from scipy.stats import theilslopes
import numpy as np

def sky(t):
    return SkyCoord(t.ra,t.dec,unit='deg')
s=pd.read_csv(root/'six_candidates.csv')
s=s[s.seed.isin([35447,91779])]
ref=pd.read_csv(root/'six_fields.csv').set_index('seed').loc[[35447,91779]]
centre=SkyCoord(20.44,57.34,unit='deg')
m,c,*_=theilslopes(s.bp_rp,s.phot_g_mean_mag,method='joint')
print('slope intercept',m,c)
rng=np.random.default_rng(94781)
rows=[]
sets=[]
for i in [0,1]:
    d=pd.read_csv(folder/f'assoc{i}.csv')
    d['pl']=d.parallax-d.tentative_parallax_bias
    dist=sky(d).separation(centre).deg
    r=sky(d).match_to_catalog_sky(sky(ref))[1].arcmin
    d['radius']=dist
    d['nearest']=r
    d['resid']=d.bp_rp-(m*d.phot_g_mean_mag+c)
    pm=np.hypot(d.pmra+1.15,d.pmdec+1.14)
    for cut,span in [(.1,.08),(.16,.16)]:
        main=(abs(d.pl-.335)<span)&(pm<cut)
        for hole in [8,12]:
            t=d[main&(dist<.4)&(r>=hole)].sort_values('source_id')
            if hole==8 and cut==[.1,.16][i]:sets.append(t)
            outer=d[main&(dist>=.8)]
            for ctrl,field in [('outer',outer),('side',d[(dist<.8)&(abs(d.pl-.335)<span)&(pm>.22)&(pm<.36)])]:
                pool=field.dropna(subset=['resid'])
                a=t.dropna(subset=['resid'])
                sim=[]
                for row in a.itertuples():
                    # Use nearest comparison stars in magnitude and parallax precision.
                    score=np.hypot((pool.phot_g_mean_mag-row.phot_g_mean_mag)/.25,np.log(pool.parallax_error/row.parallax_error)/.4)
                    v=pool.resid.values[np.argsort(score.values)[:20]]
                    sim.append(rng.choice(v,10000))
                obs=np.median(abs(a.resid))
                simulated=np.median(np.abs(sim),axis=0)
                rows.append([i,cut,hole,ctrl,len(t),len(a),obs,np.median(simulated),sum(simulated<=obs),len(simulated),sum(abs(a.resid)<.2),np.mean(np.sum(np.abs(sim)<.2,axis=0))])
a=pd.DataFrame(rows,columns='faint cut hole control n colours median_abs expected count_le draws close expected_close'.split())
a.to_csv(root/'west_sequence.csv',index=False,float_format='%.6f')
print(a[a.hole==8].round(3).to_string(index=False))
t=pd.concat(sets,ignore_index=True)
t.to_csv(root/'west_between.csv',index=False,float_format='%.7f')
matches=[]
for i,table in enumerate(tables):
    lines=[l for l in (folder/f'vscan0_{i}.tsv').read_text(encoding='utf8').splitlines() if l and not l.startswith('#')]
    if lines:
        h=pd.read_csv(io.StringIO('\n'.join([lines[0]]+lines[3:])),sep='\t')
        coords=SkyCoord(h._RAJ2000,h._DEJ2000,unit='deg')
        matches.append([table,len(h),sum(sky(t).match_to_catalog_sky(coords)[1].arcsec<2)])
    else: matches.append([table,0,0])
u=pd.read_parquet(folder/'UCC_members.parquet',columns=['Source','RA_ICRS','DE_ICRS'])
matches.append(['UCC-ID',len(u),sum(t.source_id.isin(u.Source))])
u=u[(u.RA_ICRS.between(19,22))&(u.DE_ICRS.between(56,59))]
matches.append(['UCC-position',len(u),sum(sky(t).match_to_catalog_sky(SkyCoord(u.RA_ICRS,u.DE_ICRS,unit='deg'))[1].arcsec<2)])
h=pd.read_csv(root.parent/'cassiopeia/data/noc_mem.csv')
matches.append(['noc_mem',len(h),sum(sky(t).match_to_catalog_sky(SkyCoord(l=h.l,b=h.b,unit='deg',frame='galactic'))[1].arcsec<2)])
sd=pd.read_csv(folder/'west_simbad.csv')
j,r,_=sky(t).match_to_catalog_sky(sky(sd))
print('SIMBAD',sd.iloc[j[r.arcsec<2]].main_id.tolist())
a=pd.DataFrame(matches,columns=['catalogue','rows','matches'])
a.to_csv(root/'west_between_audit.csv',index=False)
print('overlap',a[a.matches>0].values.tolist())
