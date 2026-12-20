"""Retrieve a blind all-sky spectroscopic sample from the public ESA Gaia Archive."""
import hashlib
import gzip
import io
import json
from pathlib import Path
import time
from urllib.parse import urljoin, urlparse
import xml.etree.ElementTree as ET
import requests
import pandas as pd

ROOT=Path(__file__).resolve().parent
TAP='https://gea.esac.esa.int/tap-server/tap/async'
QUERY="""SELECT b.source_id,b.solution_type,b.period,b.period_error,b.eccentricity,b.semi_amplitude_primary,b.center_of_mass_velocity,b.center_of_mass_velocity_error,b.rv_n_obs_primary,g.ra,g.dec,g.parallax,g.parallax_error,g.pmra,g.pmdec,g.pmra_error,g.pmdec_error,g.phot_g_mean_mag,g.bp_rp,g.ruwe
FROM gaiadr4.nss_two_body_orbit b JOIN gaiadr4.gaia_source g ON b.source_id=g.source_id
WHERE b.solution_type IN ('SB1','SB2') AND b.period BETWEEN 0.3 AND 1200
AND b.period_error>0 AND b.period_error<0.002*b.period AND b.rv_n_obs_primary>=15
AND b.semi_amplitude_primary>=7 AND b.center_of_mass_velocity_error>0
AND b.center_of_mass_velocity_error<3 AND g.parallax>0.55 AND g.parallax_over_error>=20 
AND g.ruwe<1.5 AND g.pm>3 AND g.phot_g_mean_mag<14.5"""
LIMIT=1000000

def fetch_csv(q,work):
    # Resume only a submitted query with precisely these parameters.
    cache=work/('.job_'+hashlib.sha256(q.encode()).hexdigest()[:12])
    if not cache.exists():
        parms=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv',QUERY=q,MAXREC=LIMIT,PHASE='RUN')
        r=requests.post(TAP,data=parms,timeout=50,allow_redirects=False)
        r.raise_for_status()
        uri=urljoin(TAP,r.headers['Location'])
        if not uri.startswith(TAP+'/'):
            raise ValueError('unexpected job address')
        cache.write_text(uri)
    base=cache.read_text()
    assert base.startswith(TAP+'/')
    last=None
    end=time.monotonic()+635
    while time.monotonic()<end:
        r=requests.get(base,timeout=30,headers={'Cache-Control':'no-cache'})
        r.raise_for_status()
        root=ET.fromstring(r.content)
        phase=root.findtext('{*}phase')
        if last!=phase:
            print(phase,flush=True)
            last=phase
        if phase=='COMPLETED':
            item=root.find('.//{*}result')
            link=item.get('{http://www.w3.org/1999/xlink}href') or base+'/results/'+item.get('id')
            link=urljoin(base,link)
            assert urlparse(link).hostname==urlparse(TAP).hostname
            data=requests.get(link,timeout=(30,210))
            data.raise_for_status()
            if not data.content.startswith(b'source_id,'):
                raise ValueError(data.content[:300])
            return data.content
        if phase in ('ERROR','ABORTED'):
            msg=root.findtext('.//{*}message')
            cache.unlink()
            raise ValueError(msg)
        time.sleep(12)
    raise TimeoutError('job still pending, rerun to resume')

def get():
    path=ROOT/'input.csv.gz'
    receipt=ROOT/'input.json'
    if path.exists() and receipt.exists():
        raw=gzip.decompress(path.read_bytes())
        stamp=json.loads(receipt.read_text())
        assert stamp['query']==QUERY and stamp['sha256']==hashlib.sha256(raw).hexdigest()
        df=pd.read_csv(io.BytesIO(raw),dtype={'source_id':str})
        assert len(df)==sum(stamp['counts'].values())
        return df
    raw=fetch_csv(QUERY,ROOT)
    frame=pd.read_csv(io.BytesIO(raw),dtype={'source_id':str})
    assert 0<len(frame)<LIMIT
    assert frame.source_id.str.fullmatch('[0-9]+').all()
    stamp=dict(query=QUERY,sha256=hashlib.sha256(raw).hexdigest(),tap=TAP,
               utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),
               counts=frame.solution_type.value_counts().to_dict())
    path.write_bytes(gzip.compress(raw,compresslevel=4,mtime=0))
    receipt.write_text(json.dumps(stamp,indent=2)+'\n')
    return frame

if __name__=='__main__':
    d=get()
    print(len(d),d.source_id.nunique(),d.solution_type.value_counts())
