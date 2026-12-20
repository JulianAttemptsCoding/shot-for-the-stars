"""Independent catalog membership and equal-area local controls around each pair."""
from fields import FOLDER,ROOT,get
from pathlib import Path
import numpy as np,pandas as pd,hashlib
from astropy.coordinates import SkyCoord
import astropy.units as u
from scipy.spatial import cKDTree
UCC=ROOT.parents[1]/'search/groups/UCC_members.parquet'
def cluster():
    assert hashlib.md5(UCC.read_bytes()).hexdigest()=='39d5affdf141bd4f2dbad6ae00435e15'
    return pd.read_parquet(UCC)

def environment(field,stars):
    a=stars.mean(numeric_only=True)
    ctr=SkyCoord(a.ra,a.dec,unit='deg')
    coords=SkyCoord(field.ra,field.dec,unit='deg')
    field=field.copy()
    field['dist_arcsec']=ctr.separation(coords).arcsec
    field['parallax_gap']=abs(field.parallax-a.parallax)
    field['dvt']=4.74047*np.hypot(field.pmra-a.pmra,field.pmdec-a.pmdec)/a.parallax
    field['target']=field.source_id.isin(stars.index)
    assert field.target.sum()==2
    # Avoid hard RUWE filtering here so that a weak or perturbed extra source is visible.
    field['near']=((field.parallax_gap<.1)&(field.dvt<1.5))
    field['loose']=((field.parallax_gap<.3)&(field.dvt<2.5))
    return field.sort_values('dist_arcsec')

def random_apertures(field):
    # Circle of radius 60 arcsec vs 180 equal circles at 4–24 arcmin.
    # Centers sampled uniformly in area, identical mask. Overlap is intentional.
    rng=np.random.default_rng(20261220)
    p=field[field.target]
    ctr=SkyCoord(p.ra.mean(),p.dec.mean(),unit='deg')
    r=np.sqrt(rng.uniform(4**2,24**2,180))
    controls=ctr.directional_offset_by(rng.uniform(0,360,180)*u.deg,r*u.arcmin)
    out={}
    for kind in ['near','loose']:
        other=field[~field.target&field[kind]]
        count=np.zeros(len(controls),int)
        if len(other):
            ids,_,_,_=SkyCoord(other.ra,other.dec,unit='deg').search_around_sky(controls,60*u.arcsec)
            count=np.bincount(ids,minlength=len(controls))
        out.update({kind+'_others_60':int((other.dist_arcsec<60).sum()),kind+'_others_1deg':len(other),
            kind+'_mean_per_60':float(count.mean()),kind+'_nonempty':int((count>0).sum())})
    return out

def neighbors(ucc,s):
    member=ucc[ucc.name=='ngc6793'].copy().reset_index(drop=True)
    assert member.Source.astype(str).isin([s.source1,s.source2]).sum()==2
    sky=SkyCoord(member.RA_ICRS,member.DE_ICRS,unit='deg')
    ids,js,sep,_=sky.search_around_sky(sky,s.sep*u.arcsec)
    d=member[(member.probs>=.5)]
    k=ids<js
    ids,js=ids[k],js[k]
    dp=np.hypot(member.pmRA.to_numpy()[ids]-member.pmRA.to_numpy()[js],member.pmDE.to_numpy()[ids]-member.pmDE.to_numpy()[js])
    # Compare using the DR3 motion of the selected pair, matching the UCC release.
    subset=member[member.Source.astype(str).isin([s.source1,s.source2])]
    dm=np.hypot(np.ptp(subset.pmRA),np.ptp(subset.pmDE))
    vr=member[(member.e_RV<3)&member.RV.notna()].RV
    print('NGC 6793',len(member),len(d),'small-angle pairs',len(ids),'also motion',int((dp<=dm+1e-8).sum()),'DR3 gap',dm,'median RV',vr.median(),'n',len(vr))
    return pd.DataFrame(dict(source1=member.Source.to_numpy()[ids],source2=member.Source.to_numpy()[js],sep=sep.arcsec[k],dpm=dp))

def main():
    d=get().set_index('source_id')
    sample=pd.read_csv(ROOT/'prior_screen.csv',dtype={'source1':str,'source2':str})
    ucc=cluster()
    ids=pd.read_csv(FOLDER/'extra_d3.csv',dtype=str)
    assert (ids.probable_match=='true').all() and ids.dr3_source_id.is_unique
    membership=ucc[ucc.Source.astype(str).isin(ids.dr3_source_id)]
    membership.to_csv(FOLDER/'membership.csv',index=False)
    rows=[]
    for i in (12,28,15):
        s=sample.loc[i]
        allstars=pd.read_csv(FOLDER/f'field{i}.csv',dtype={'source_id':str})
        e=environment(allstars,d.loc[[s.source1,s.source2]])
        e[(e.dist_arcsec<600)&e.loose].to_csv(FOLDER/f'neighbors{i}.csv',index=False)
        assert (e.near<=e.loose).all()
        rows.append(dict(row=i,total=len(e),**random_apertures(e)))
        print(rows[-1])
    pd.DataFrame(rows).to_csv(FOLDER/'controls.csv',index=False)
    neighbors(ucc,sample.loc[12]).to_csv(FOLDER/'cluster_pairs.csv',index=False)
if __name__=='__main__':main()
