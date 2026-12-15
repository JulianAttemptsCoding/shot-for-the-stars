import requests,re
from pathlib import Path
dir=Path('groups');dir.mkdir(exist_ok=True)
def get(k,where,full=False):
 f=dir/(k+'.csv')
 if f.exists():return
 cols="source_id,ra,dec,parallax,parallax_error,pmra,pmdec,phot_g_mean_mag,bp_rp,radial_velocity"
 if full:cols+=',pmra_error,pmdec_error,radial_velocity_error,ruwe'
 q=f"SELECT TOP 1500000 {cols} FROM gaiadr4.gaia_source WHERE "+where
 (dir/(k+'.txt')).write_text(q)
 r=requests.get('https://gea.esac.esa.int/tap-server/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=1500000,QUERY=q),timeout=180)
 print(k,r.status_code,len(r.content),r.content[:130])
 if r.ok and r.content.startswith(b'source_id'):f.write_bytes(r.content)
 else:(dir/(k+'.err')).write_bytes(r.content)


