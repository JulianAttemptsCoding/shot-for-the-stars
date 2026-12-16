"""Download Gaia DR4 astrometry, field stars and 2MASS epochs for the candidate pairs (network)."""
import pandas as pd, requests, pathlib, io, time
CACHE=pathlib.Path('cache'); CACHE.mkdir(exist_ok=True)
GAIA='https://gea.esac.esa.int/tap-server/tap/sync'
PAIRS=pd.read_csv('../triples/review.csv',dtype={'id1':'int64','id2':'int64'})
KEEP=[0,2,3,5,6,8]            # review rows not already in WDSS or the 5 kpc catalogue
COLS='source_id,ra,dec,ref_epoch,parallax,parallax_error,pmra,pmra_error,pmdec,pmdec_error,phot_g_mean_mag,bp_rp,radial_velocity,radial_velocity_error,ruwe'
def tap(name,q):
    p=CACHE/name
    if not p.exists():
        r=requests.post(GAIA,data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=600); r.raise_for_status()
        assert not r.text.startswith('<'),r.text[:500]; p.write_text(r.text)
    return pd.read_csv(p)
def vizier(name,cat,ra,dec,arcsec,cols='**'):
    p=CACHE/name
    if not p.exists():
        r=requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params={'-source':cat,'-c':f'{ra} {dec}','-c.rs':arcsec,'-out':cols,'-out.max':200},timeout=120)
        r.raise_for_status(); p.write_text(r.text)
    return p.read_text()
if __name__=='__main__':
    P=PAIRS.loc[KEEP]
    ids=','.join(str(i) for i in pd.concat([P.id1,P.id2]))
    tap('stars.csv',f'SELECT {COLS} FROM gaiadr4.gaia_source WHERE source_id IN ({ids})')
    tap('orbits.csv',f'SELECT source_id,period,center_of_mass_velocity,center_of_mass_velocity_error,semi_amplitude_primary,eccentricity FROM gaiadr4.nss_two_body_orbit WHERE source_id IN ({ids})')
    for r in P.itertuples():
        for rad in (0.25,0.1,0.05):   # crowded Milky Way fields time out at large radii
            try:
                f=tap(f'field_{r.id1}.csv',f"SELECT source_id,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{r.ra},{r.dec},{rad})) AND phot_g_mean_mag<18.5 AND parallax IS NOT NULL"); break
            except requests.HTTPError as e: print(r.id1,rad,e)
        for cat,tag,rad in [('II/246/out','2mass',30),('B/wds/wds','wds',120),('J/MNRAS/506/2269/catalog','elbadry',60),('J/ApJS/247/66/table4','superwide',60),('J/ApJS/247/66/table5','superwide5',60)]:
            vizier(f'{tag}_{r.id1}.tsv',cat,r.ra,r.dec,rad)
        print(r.id1,'ok',flush=True); time.sleep(1)
