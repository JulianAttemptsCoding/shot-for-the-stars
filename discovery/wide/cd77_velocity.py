"""CD-77 721 velocity audit. Recreate from frozen public queries and Gaia ranges."""
import os
from pathlib import Path
import sys
import tempfile

from astropy.coordinates import SkyCoord
import numpy as np
import pandas as pd

HERE=Path(__file__).resolve().parent
DATA=HERE/"checks/cd77spec"
ROOT=HERE.parents[1]
A,B,C="5779382867667792128","5779382867668852864","5779383451783347328"
NAME="15234885-7823452"


def epochs():
    path=DATA/"epochs.csv"
    if not path.is_file():
        sys.path.insert(0,str(ROOT))
        from doubles import fetch_epoch as rv
        rv.targets[:]=[int(k) for k in (A,B,C)]
        rv.fields.extend(["rv_assumed_sb2","raw_radial_velocity_error","emission_lines"])
        cwd=Path.cwd()
        with tempfile.TemporaryDirectory() as t:
            try:
                os.chdir(t)
                Path("cache").mkdir()
                raw=rv.pa.concat_tables(list(rv.fetch())).to_pandas()
                assert set(raw.source_id)==set(rv.targets)
                raw.sort_values(["source_id","obs_time_rv"]).to_csv(path,index=False)
            finally:
                os.chdir(cwd)
    d=pd.read_csv(path,dtype={"source_id":str,"transit_id":str})
    assert not d.duplicated(["source_id","transit_id"]).any()
    assert set(d.source_id)=={A,B,C}
    assert d.rv_validity_flag.eq(d.rv_invalid_reason==0).all()
    assert set(d[~d.rv_validity_flag].rv_invalid_reason)=={2048}
    counts=d.groupby("source_id").rv_validity_flag.agg(["size","sum"])
    assert counts.loc[[A,B,C]].values.tolist()==[[36,36],[6,0],[16,0]]
    print(counts)


def visits(name):
    text=(DATA/(name+".tsv")).read_text(encoding="utf8")
    assert "#Name: III/286/allvis" in text and "#Column" in text and "Error=" not in text
    return [s for s in text.splitlines() if s.strip() and not s.startswith("#")]


def main():
    epochs()
    info=(DATA/"ids.tsv").read_text(encoding="utf8")
    row=next(s for s in info.splitlines() if s.strip().startswith("407010196"))
    assert row.split()[3:5]==[NAME,C] and "230.953570" in info
    con=visits("control")[3:]
    assert len(con)==12 and all(s.startswith("2M00005290-7251329") for s in con)
    assert not visits("cone") and not visits("alias")
    assert "2M"+NAME in (DATA/"alias.tsv").read_text()
    for table in ("boss","apogee"):
        cat=pd.read_csv(DATA/(table+".csv"),comment="#")
        assert len(cat)==1 and 19<cat.ra.iloc[0]<20 and 57<cat.dec.iloc[0]<58
    assert len(pd.read_csv(DATA/"eso.csv"))==0
    assert "HD10700" in set(pd.read_csv(DATA/"esopos.csv").target_name)
    gal=np.load(ROOT/"search/groups/galah_dr4_index.npy",mmap_mode="r")
    assert len(gal)==917588 and not np.any(gal["gaiadr3_source_id"]==int(C))
    assert not np.any(gal["tmass_id"]==NAME.encode())
    allpos=SkyCoord(gal["ra"],gal["dec"],unit="deg")
    ref=SkyCoord(230.95310994,-78.39596950,unit="deg")
    dist=ref.separation(allpos).arcsec
    assert gal["sobject_id"][np.nanargmin(dist)]==170411004101123 and np.nanmin(dist)>94
    print("Nearest GALAH (arcsec)",np.nanmin(dist))
    c=pd.read_csv(DATA.parent/"extra_orbits.csv",dtype={"source_id":str}).set_index("source_id")
    error=c.loc[A,"center_of_mass_velocity_error"]
    lim=pd.read_csv(HERE/"outer_limits.csv")
    for mass in (2,3):
        row=lim[(lim.solar_masses==mass)&(lim.separation_factor==1)].iloc[0]
        assert abs(np.hypot(row.projected_speed,row.radial_allowance)-row.escape)<1.e-6
        print(mass,"solar masses, reference, residual allowance, 3-sigma threshold if outer error=0.2",
              row.ideal_secondary_rv,row.radial_allowance,row.escape+3*np.hypot(error,.2))


if __name__=="__main__":
    main()
