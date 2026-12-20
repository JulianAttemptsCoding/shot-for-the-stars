"""Cached NASA calendar vs tess-point. Use a verified PyPI wheel from the study."""
from pathlib import Path
import hashlib
import json
import sys
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

HERE = Path(__file__).resolve().parent
WHEEL = HERE.parents[1]/'search/groups/tess_point-0.9.5.post1-py3-none-any.whl'
DIGEST = "531ba098885f107f86e060e00861dbeb3c635243fd56da05599d62cfab15123d"
if not WHEEL.exists():
    raise FileNotFoundError("Use pip download tess-point==0.9.5.post1 --only-binary=:all: --no-deps -d search/groups")
if hashlib.sha256(WHEEL.read_bytes()).hexdigest()!=DIGEST:
    raise ValueError("Unexpected public package hash")
sys.path.insert(0,str(WHEEL))
import tess_stars2px as tp

TIC, RA, DEC = 454543162,171.9493514,-72.1907623


def sep(ra,dec):
    d = np.sin(np.radians((dec-DEC)*.5))**2
    d += np.cos(np.radians(dec))*np.cos(np.radians(DEC))*np.sin(np.radians((ra-RA)*.5))**2
    return np.degrees(2*np.arcsin(np.sqrt(np.clip(d,0,1))))


def nearest_edge(fp,cam,ccd):
    # Approximate physical boundaries in the zero-based science-pixel frame.
    # Use each smooth edge independently, including both endpoints.
    def distance(x,y):
        return sep(*fp.pix2radec_nocheck_single(cam,ccd,[x,y]))
    ends = (-.5,2047.5)
    vals = [distance(x,y) for x in ends for y in ends]
    for fixed in ends:
        for fun in (lambda p:distance(fixed,p),lambda p:distance(p,fixed)):
            opt = minimize_scalar(fun,method='bounded',bounds=ends,options={'xatol':.5})
            assert opt.success
            vals.append(opt.fun)
    return float(min(vals))


def main():
    schedule = pd.read_csv(HERE/'sector_calendar.csv').set_index('sector')
    assert set(schedule.index)==set(range(108,135))
    calibration = json.loads((HERE/'2026-12-18-sectors.json').read_text())['results']
    past = {(int(r["sector"]),int(r["camera"]),int(r["ccd"])) for r in calibration}
    result = tp.tess_stars2px_function_entry(TIC,RA,DEC)
    sc = result[-1]
    matches = pd.DataFrame(dict(zip(['sector','camera','ccd','col','row'],result[3:8])))
    assert set(map(tuple,matches[['sector','camera','ccd']].to_numpy()))==past
    assert len(matches)==len(past)==6
    checks = []
    for d in matches.itertuples():
        ra,dec,_ = tp.tess_stars2px_reverse_function_entry(d.sector,d.camera,d.ccd,d.col,d.row,scInfo=sc)
        checks.append(sep(ra,dec)*3600)
    matches['roundtrip_arcsec'] = checks
    assert max(checks)<40
    matches.to_csv(HERE/'camera_check.csv',index=False)
    print("Recovered",len(matches),"observed detectors. Maximum roundtrip offset (arcsec)",max(checks))
    rows = []
    for sector,d in schedule.iterrows():
        i = list(sc.sectors).index(sector)
        assert max(abs(sc.ras[i]-d.ra),abs(sc.decs[i]-d.dec),abs(sc.rolls[i]-d['roll']))<.01
        delta = sep(sc.camRa[:,i],sc.camDec[:,i])
        # A camera covers about 24 x 24 degrees. A 30 degree search includes
        # every camera capable of a near miss, with ample extra margin.
        cams = np.flatnonzero(delta<30)
        distances = [(nearest_edge(sc.fpgObjs[i],cam,chip),cam+1,chip+1)
                     for cam in cams for chip in range(4)]
        dist,cam,chip = min(distances,default=(np.nan,0,0))
        rows.append(dict(sector=sector,nearest_center_deg=delta.min(),
                         edge_deg=dist,camera=cam,ccd=chip))
    a = pd.DataFrame(rows)
    a.to_csv(HERE/'near_misses.csv',index=False)
    print(a[a.sector.between(111,114)].round(3).to_string(index=False))
    print("Closest scheduled edge",a.loc[a.edge_deg.idxmin()].to_dict())
    # Independent direction perturbations around the star; stress, not a
    # probability distribution for future spacecraft attitudes.
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    start = SkyCoord(RA,DEC,unit='deg')
    offsets = start.directional_offset_by(np.arange(0,360,15)*u.deg,.10*u.deg)
    r = tp.tess_stars2px_function_entry(np.arange(1,25),offsets.ra.deg,offsets.dec.deg,scInfo=sc)
    new = set(int(s) for s in r[3] if 108<=s<=134)
    print("Sectors straddled by a 0.10 degree test ring",sorted(new))


if __name__=='__main__':
    main()
