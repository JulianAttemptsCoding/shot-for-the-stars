from analysis import *
import requests
from concurrent.futures import ThreadPoolExecutor

def neighbor(star):
    tic,sid,key,ra,dec,sectors = star
    d = pd.read_csv(CACHE/f'alias_{key}_near')
    d = d[(d.phot_g_mean_mag<16.5)&(d.source_id!=sid)]
    r = SkyCoord(d.ra,d.dec,unit='deg').separation(SkyCoord(ra,dec,unit='deg')).arcsec
    row = d.iloc[r.argmin()]
    return (int(d.source_id.iloc[r.argmin()]),None,key+'comp',row.ra,row.dec,[]),min(r)

def get(name,url,**params):
    path = CACHE/('alias_'+name)
    if path.exists():
        return
    r = requests.get(url,params=params,timeout=150)
    r.raise_for_status()
    if r.content[:1]==b'<':
        raise ValueError(name)
    path.write_bytes(r.content)


def fetch(star):
    tic,sid,key,ra,dec,sectors = star
    for i in sectors:
        parts = '/'.join(f'{tic:016}'[k:k+4] for k in range(0,16,4))
        uri = f'mast:HLSP/qlp/s{i:04}/{parts}/hlsp_qlp_tess_ffi_s{i:04}-{tic:016}_tess_v01_llc.fits'
        get(f'{tic}_qlp{i:04}','https://mast.stsci.edu/api/v0.1/Download/file',uri=uri)
        get(f'{key}_s{i}.zip','https://mast.stsci.edu/tesscut/api/v0.1/astrocut',
            x=9,y=9,sector=i,units='px',ra=ra,dec=dec)
    queries = {'orb':f'SELECT * FROM gaiadr4.nss_two_body_orbit WHERE source_id={sid}',
               'near':f"SELECT source_id,ra,dec,phot_g_mean_mag FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.05))"}
    if key.isdigit():
        queries['eb'] = f'SELECT * FROM gaiadr4.vari_eclipsing_binary WHERE source_id={sid}'
        path = CACHE/f'alias_{key}_vill'
        if not path.exists():
            r = requests.get(f'https://tessebs.villanova.edu/{tic}',timeout=45)
            r.raise_for_status()
            path.write_bytes(r.content)
    for suffix,q in queries.items():
        get(key+'_'+suffix,'https://gea.esac.esa.int/tap-server/tap/sync',
            request='doQuery',lang='ADQL',format='csv',query=q)
    for obj in ([star] if key in ('new','alt') else []):
        get(obj[2]+'_ztf','https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves',
            POS=f'CIRCLE {obj[3]:.7f} {obj[4]:.7f} 0.0007',FORMAT='CSV')
        print(obj[0],len(ground(obj)),flush=True)


if __name__=='__main__':
    CACHE.mkdir(parents=True,exist_ok=True)
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(fetch,STARS))
