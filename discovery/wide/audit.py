"""Offline audit of the frozen screen and follow-up tables. No network."""
import hashlib
import re
import tarfile

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord

from fetch import OUT, CACHE
from screen import select


def links():
    found = {}
    for key in ['nss_resolved_pair', 'nss_resolved_pair_supp', 'nss_multiplicity',
                'resolved_pair_orbit','optical_pair','gbms_multiples']:
        rows = pd.read_csv(OUT/f'checks/{key}.csv',dtype=str)
        for a,others in rows.itertuples(index=False,name=None):
            for b in re.findall(r'\d+',others):
                found.setdefault(frozenset((int(a),int(b))),[]).append(key)
    assert 'nss_resolved_pair' in found[frozenset((4850065709903561600,4850065709903561728))]
    assert 'nss_multiplicity' in found[frozenset((5951373012009897984,5951373012009898624))]
    return found


def vizier(row):
    response = (OUT/f'checks/viz{row.primary}.tsv').read_text(encoding='utf8')
    assert '#ERROR' not in response and 'truncated' not in response.lower()
    blocks = {}
    for table in response.split('#Table')[1:]:
        name = table.split('#Name: ')[1].splitlines()[0]
        records = [s.split('\t') for s in table.splitlines() if re.match(r'^\s*\d+\.\d+\t',s)]
        assert len(records)<100
        blocks[name] = records
    masses = blocks['II/246/out']
    sky = SkyCoord([float(x[2]) for x in masses],[float(x[3]) for x in masses],unit='deg')
    indices,dist,_ = SkyCoord([row.ra,row.ra2],[row.dec,row.dec2],unit='deg').match_to_catalog_sky(sky)
    matches = len(set(indices))==2 and dist.arcsec.max()<1.5
    sec = masses[indices[1]]
    return dict(wds35=len(blocks['B/wds/wds']),eb35=len(blocks['J/MNRAS/506/2269/catalog']),
                both_2mass=matches,secondary_2mass=sec[1].strip() if matches else '',
                flags=sec[-1].strip() if matches else '',
                sep_2mass=sky[indices[0]].separation(sky[indices[1]]).arcsec if matches else np.nan)


def msc(t):
    path=CACHE/'newmsc-20260619.tar.gz'
    assert hashlib.sha256(path.read_bytes()).hexdigest()=='4471cfba7c84e9c604083c87e729cad96eb72b0813259ef8097aad136780d535'
    with tarfile.open(path,'r:gz') as archive:
        stars=[line.split(b'|') for line in archive.extractfile('comp.tsv') if line.strip()]
    ref=SkyCoord([float(s[1]) for s in stars],[float(s[2]) for s in stars],unit='deg')
    assert SkyCoord('07h34m35.87s','+31d53m17.8s').separation(ref).arcsec.min()<3
    return SkyCoord(t.ra,t.dec,unit='deg').match_to_catalog_sky(ref)[1].arcsec


def main():
    p=pd.read_csv(OUT/'primaries.csv')
    b=pd.read_csv(OUT/'neighbors.csv.gz')
    allpairs=pd.read_csv(OUT/'matches.csv')
    for off,expected in enumerate(pd.read_csv(OUT/'counts.csv').to_dict('records')):
        rows,counts=select(p,b,bool(off))
        assert counts==expected
        if not off:
            keys=['primary','secondary']
            assert set(map(tuple,rows[keys].values))==set(map(tuple,allpairs[keys].values))
            assert len(rows)==len(allpairs)
    controls=allpairs[allpairs.known5 & (allpairs.wds_arcsec<5)].head(2)
    assert len(controls)==2
    for x in controls.itertuples():
        c=vizier(x)
        assert c['eb35'] and c['wds35']
    t=allpairs[allpairs.shortlist].copy()
    assert t.primary.nunique()==len(t)==11 and t.secondary.nunique()==11
    gaia=links()
    wdss=pd.read_csv(OUT/'wdss.csv').set_index('primary')
    velocities=pd.read_csv(OUT/'checks/rvs.csv').set_index('source_id')
    dr3=pd.read_csv(OUT/'checks/dr3.csv').set_index('source_id')
    t['msc_arcsec']=msc(t)
    summary=[]
    for x in t.itertuples():
        pair=frozenset((x.primary,x.secondary))
        v=vizier(x)
        assert v['eb35']==v['wds35']==0
        result='|'.join(sorted(set(gaia.get(pair,[]))))
        if not result:
            if wdss.loc[x.primary,'hits60']:
                result='WDSS '+wdss.loc[x.primary,'record'].split()[0]
        rv=velocities.loc[x.secondary] if x.secondary in velocities.index else None
        usable=rv is not None and str(rv.radial_velocity_single_is_valid).lower()=='true'
        old=np.nan
        if pair.issubset(dr3.index):
            one,two=dr3.loc[x.primary],dr3.loc[x.secondary]
            old=abs(one.parallax-two.parallax)/np.hypot(one.parallax_error,two.parallax_error)
        if usable:
            assert abs(x.rv2-rv.radial_velocity_single)<.001
        summary.append(dict(**v,prior_link=result or 'open',dr3_plx_z=old,
            delta_rv=x.rv2-x.gamma if usable else np.nan,
            sigma_rv=np.hypot(x.rv2_err,x.gamma_err) if usable else np.nan,
            rv_p=rv.rv_chisq_pvalue if usable else np.nan,
            deblended=rv.rv_nb_deblended_transits if usable else np.nan))
    output=pd.concat([t.reset_index(drop=True),pd.DataFrame(summary)],axis=1)
    print(output[['primary','msc_arcsec','prior_link','dr3_plx_z','flags','sep_2mass','delta_rv','sigma_rv']].round(3).to_string(index=False))
    output.to_csv(OUT/'audit.csv',index=False)


if __name__=='__main__':
    main()
