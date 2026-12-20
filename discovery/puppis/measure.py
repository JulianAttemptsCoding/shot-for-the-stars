"""Re-measure public PS1 y warps. See protocol.md for acceptance tests."""
from pathlib import Path
import hashlib
import warnings

from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
from astropy.time import Time
from astropy.coordinates import SkyCoord
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

ROOT = Path(__file__).resolve().parent
A,B,C = ("303387474224649"+s for s in ("4848","5744","1136"))
URL = "https://ps1images.stsci.edu/cgi-bin/fitscut.cgi"
STARS = pd.read_csv(ROOT.parents[1]/"doubles/cache/field_3033874742246494848.csv",
                    dtype={"source_id":str}).set_index("source_id")
MASKS = (7,9)


def read(row):
    f = ROOT / row.shortname
    if not f.exists():
        import requests
        response = requests.get(URL,params=dict(ra=113.77813192,dec=-12.20947425,
                                size=512,format="fits",red=row.filename),timeout=45)
        response.raise_for_status()
        if not response.content.startswith(b"SIMPLE"):
            raise ValueError("Expected a FITS cutout")
        f.write_bytes(response.content)
    data,h = fits.getdata(f,header=True)
    assert data.shape==(512,512) and h["FPA.FILTER"].startswith(row.filter+".")
    assert abs(h["MJD-OBS"]-row.mjd)<.002
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", FITSFixedWarning)
        wcs = WCS(h).celestial
    return data.astype(float), wcs, h["MJD-OBS"], hashlib.sha256(f.read_bytes()).hexdigest()


def project(wcs, mjd):
    dt = Time(mjd,format="mjd").jyear-2017.5
    ra = STARS.ra + STARS.pmra*dt/(3600000*np.cos(np.deg2rad(STARS.dec)))
    dec = STARS.dec + STARS.pmdec*dt/3600000
    x,y = wcs.all_world2pix(ra,dec,0)
    use = (x>18)&(y>18)&(x<493)&(y<493)
    return {key: np.array([i,j]) for key,i,j in zip(STARS.index[use],x[use],y[use])}


def mad(v):
    return np.median(abs(v-np.median(v)))*1.4826


def center(im, pos, inner=0):
    # Circular Moffat plus sky. Use relative coordinates at the nearest pixel.
    outer = 16 if inner else 9
    cx,cy = np.rint(pos).astype(int)
    y,x = np.mgrid[-outer:outer+1,-outer:outer+1]
    z = im[y+cy,x+cx]
    r = np.hypot(x,y)
    use = np.isfinite(z)&(r<=outer)&(r>=inner)
    if use.sum()<.58*np.pi*(outer**2-inner**2) or np.count_nonzero(use&(r<inner+2))<6:
        return np.full(2,np.nan),0.,np.nan
    x,y,z,r = (v[use] for v in (x,y,z,r))
    bg = np.median(z[r>outer-2])
    scale = np.percentile(z[r<inner+2.5],70)-bg
    if scale <= 0:
        return np.full(2,np.nan),0.,np.nan
    z = (z-bg)/scale
    def residual(pars):
        u,v,width,amp,b0,bx,by = pars
        profile = ((width**2+inner**2)/(width**2+(x-u)**2+(y-v)**2))**2.5
        return b0+bx*x+by*y+amp*profile-z
    sol = least_squares(residual,[0,0,4,1.4,0,0,0],
        bounds=([-4,-4,1,.02,-2,-.15,-.15],[4,4,11,10,2,.15,.15]),
        loss="soft_l1",f_scale=.055,max_nfev=90)
    u,v,width,amp = sol.x[:4]
    sn = amp/max(1.e-10,mad(sol.fun))
    fwhm = 2*width*np.sqrt(2**.4-1)
    if not sol.success or max(abs(u),abs(v))>3.5 or (not inner and not 2 < fwhm < 9):
        return np.full(2,np.nan),0.,fwhm
    return np.array([cx+u,cy+v]),sn,fwhm


def vector(wcs, start, end):
    if not np.isfinite([start,end]).all():
        return np.full(2,np.nan)
    a,b = SkyCoord(wcs.all_pix2world([start,end],0),unit="deg")
    return np.array([d.arcsec for d in a.spherical_offsets_to(b)])


def measure(row, masked=False):
    im,wcs,mjd,sha = read(row)
    pos = project(wcs,mjd)
    refs = []
    for k in pos:
        if k in [A,B,C] or STARS.loc[k,"phot_g_mean_mag"]<13:
            continue
        q,sn,width = center(im,pos[k])
        if sn>8:
            res = vector(wcs,pos[k],q)
            refs.append(dict(mjd=mjd,source_id=k,east=res[0],north=res[1],sn=sn,width=width))
    residuals = np.array([[r["east"],r["north"]] for r in refs]).reshape((-1,2))
    shift = np.median(residuals,axis=0) if refs else np.array([np.nan,np.nan])
    scatter = np.median(np.linalg.norm(residuals-shift,axis=1)) if refs else np.nan
    a,a2 = (center(im,pos[A],r)[0] for r in MASKS)
    c,c2 = (center(im,pos[C],r)[0] for r in MASKS)
    b,sn,width = (np.full(2,np.nan),0.,np.nan) if masked else center(im,pos[B])
    v = vector(wcs,a,b)
    da = vector(wcs,pos[A],a)-shift
    db = vector(wcs,pos[B],b)-shift
    dc = vector(wcs,pos[C],c)-shift
    mask = np.linalg.norm(vector(wcs,a,a2))
    cres = np.linalg.norm(dc)
    checks = dict(refs=len(refs)>=5, scatter=scatter<.15, bright=cres<.3,
                  mask=mask<.20)
    if not masked:
        checks["faint"] = sn>8
    return dict(mjd=mjd,sha256=sha,night=int(mjd),nref=len(refs),scatter=scatter,
                bright=cres,mask=mask,bright_mask=np.linalg.norm(vector(wcs,c,c2)),
                sn=sn,width=width,east=v[0],north=v[1],
                rho=np.linalg.norm(v),pa=np.degrees(np.arctan2(*v))%360,
                Ae=da[0],An=da[1],Be=db[0],Bn=db[1],Ce=dc[0],Cn=dc[1],
                failed="+".join(k for k in checks if not checks[k])),refs


def main():
    frames = pd.read_csv(ROOT/"warp.txt",sep=r"\s+")
    frames = frames[(frames["filter"]=="y")&(frames.badflag==0)]
    assert len(frames)==17
    results,refs = [],[]
    for row in frames.itertuples():
        d,r = measure(row)
        results.append(d)
        refs.extend(r)
    df = pd.DataFrame(results)
    df.to_csv(ROOT/"measurements.csv",index=False)
    pd.DataFrame(refs).to_csv(ROOT/"references.csv",index=False)
    print(df[["night","nref","scatter","bright","mask","sn","rho","pa","failed"]].round(3).to_string(index=False))
    ok = df[df.failed==""]
    nights = ok.groupby("night").median(numeric_only=True)
    print("accepted",len(ok),"exposures",len(nights),"nights")
    if len(nights):
        print(nights[["mjd","rho","pa","east","north","bright","mask","Ae","An","Be","Bn"]].round(4))
        nights.to_csv(ROOT/"nights.csv")


if __name__ == "__main__":
    main()
