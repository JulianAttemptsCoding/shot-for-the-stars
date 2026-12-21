"""FFI cutout aperture photometry (all TESScut sectors) for one target, saved in tess_check.py's .npy format.
Usage: tess_cut.py SOURCE_ID RA DEC"""
import sys, os, warnings, numpy as np, lightkurve as lk
from astropy.coordinates import SkyCoord; import astropy.units as u
from astroquery.mast import Tesscut
warnings.filterwarnings('ignore'); sys.path.insert(0, '../gaia_transits')
from tesscut_phot import photometry
sid, ra, dec = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]); coord = SkyCoord(ra * u.deg, dec * u.deg)
D = os.path.abspath('../../.moonshot-local/tesscut_hw'); os.makedirs(D, exist_ok=True)
T, F, S = [], [], []
for s in sorted(Tesscut.get_sectors(coordinates=coord)['sector']):
    try:
        tpf = lk.search_tesscut(coord, sector=int(s))[0].download(cutout_size=13, download_dir=D)
        sc, rad, t, f = photometry(tpf, coord)
    except Exception as e:
        print('sector', s, 'failed', str(e)[:80], flush=True); continue
    T.append(t + 2457000); F.append(f); S.append(np.full(len(t), int(s))); print('sector', s, 'aperture', rad, 'px, 1-h scatter', round(sc * 1e6), 'ppm', flush=True)
np.save(f'../../.moonshot-local/tesscut_{sid}.npy', np.vstack([np.concatenate(T), np.concatenate(F), np.concatenate(S)]))
