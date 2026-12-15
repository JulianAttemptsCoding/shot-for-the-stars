import hashlib, requests
from pathlib import Path
def fetch_noc(target):
    for key,check in [('para','f1098a414dd22ff6a3b652d4f76c6187'),('mem','e43e1afbd2da8e6659718c17464ae68a')]:
        dest=target/f'noc_{key}.csv'
        url='https://zenodo.org/records/24431850/files/noc_2026_'+key+'_submit.csv?download=1'
        if not dest.exists():
            r=requests.get(url,timeout=75)
            r.raise_for_status()
            assert hashlib.md5(r.content).hexdigest()==check
            dest.write_bytes(r.content)
        assert hashlib.md5(dest.read_bytes()).hexdigest()==check
def compare():
    import pandas as pd
    from astropy.coordinates import SkyCoord
    root=Path(__file__).resolve().parent
    p=pd.read_csv(root/'data/noc_para.csv')
    m=pd.read_csv(root/'data/noc_mem.csv')
    assert len(p)==486
    def gal(t):
        return SkyCoord(l=t.l.values,b=t.b.values,unit='deg',frame='galactic')
    import numpy as np
    # Audit angular radii on a sphere, including longitude wraparound.
    j=p.set_index('name').loc[m.name].reset_index()
    dist=gal(j).separation(gal(m)).deg
    q=m.assign(radius=dist).groupby('name').radius.quantile(.9)
    p['computed_r90']=p.name.map(q)
    assert p.computed_r90.notna().all()
    suspect=p.loc[abs(p.computed_r90-p.r90)>.01,['name','l','b','n','r90','computed_r90']].copy()
    suspect.to_csv(root/'results/noc_radii.csv',index=False,float_format='%.6f')
    print('radius differences >0.01 deg',len(suspect))
    h=m[m.name=='Dutra-Bica_58']
    centre=p[p.name=='Dutra-Bica_58'].iloc[0]
    def radii(l,b):
        x=np.sin(np.deg2rad(h.b-b)/2)**2+np.cos(np.deg2rad(h.b))*np.cos(np.deg2rad(b))*np.sin(np.deg2rad(h.l-l)/2)**2
        return np.rad2deg(2*np.arcsin(np.sqrt(x)))
    circ=np.rad2deg(np.angle(np.mean(np.exp(1j*np.deg2rad(h.l)))))%360
    tests=[]
    for label,l,b in [('catalogue',centre.l,centre.b),('ordinary_mean',h.l.mean(),h.b.mean()),('circular_mean',circ,h.b.mean())]:
        radius=radii(l,b)
        tests.append([label,l,b,*np.quantile(radius,[.5,.9]),radius.max()])
    assert np.isclose(tests[0][4],centre.computed_r90)
    diag=pd.DataFrame(tests,columns='centre longitude latitude r50 r90 maximum'.split())
    diag.to_csv(root/'results/longitude_check.csv',index=False,float_format='%.6f')
    rows=[]
    for name,path in [('Cassiopeia',root/'data/hit20282.csv'),('Auriga',root.parent/'auriga/results/bright.csv')]:
        s=pd.read_csv(path)
        centre=SkyCoord(s.ra.median(),s.dec.median(),unit='deg').galactic
        sep=centre.separation(gal(p)).deg
        j=sep.argmin()
        near=SkyCoord(s.ra.values,s.dec.values,unit='deg').galactic.match_to_catalog_sky(gal(m))[1].arcsec
        rows.append([name,len(s),len(m),p.name[j],sep[j],p.r90[j],(sep/p.computed_r90).min(),near.min(),sum(near<2)])
    a=pd.DataFrame(rows,columns='field seeds catalogue_rows nearest_centre separation_deg r90_deg minimum_recomputed_r90_ratio nearest_member_arcsec matches_2arcsec'.split())
    a.to_csv(root/'results/noc.csv',float_format='%.5f',index=False)
    print(a.to_string(index=False))
if __name__=='__main__':compare()
