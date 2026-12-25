"""Fetch every Gaia DR4 row that bears on the orbits and masses of the six systems (NSS tables, masses, FLAME, RVS, astrometry).
usage: python rv_fetch_gaia.py <outdir>. Writes <outdir>/<table>.csv; a table with no row for any system is written with a header only."""
import sys, os
from concurrent.futures import ThreadPoolExecutor
from rv_tap import run
SRC = {'Kepler-1541': 2131643641112197888, 'TOI-5761': 548058859427458688, 'TOI-5307': 2581395161599229952, 'TOI-6493': 5505926113861515392,
       'CTOI-290048573': 6803255276634099456, 'TIC-238067278': 5504808387274770944}
TABS = '''nss_two_body_orbit nss_two_body_orbit_supp nss_masses nss_masses_supp nss_acceleration_astro nss_acceleration_astro_supp nss_non_linear_spectro nss_multiple_orbits
nss_multiple_orbits_supp nss_multiplicity nss_vim_fl rvs_two_body_orbit nss_orbital_alternative_validation_criteria_k1_a0 nss_orbital_alternative_validation_criteria_k1_a23
gaia_exoplanet_candidates vari_compact_companion vari_eclipsing_binary vari_planetary_transit ap_xp ap_xp_supp ap_rvs all_source_rvs all_source_flags all_source_astrometry gaia_source vari_rad_vel_statistics'''.split()
if __name__ == '__main__':
    d = sys.argv[1]; os.makedirs(d, exist_ok=True); ids = ','.join(str(v) for v in SRC.values())
    def one(t):
        f = f'{d}/{t}.csv'
        if os.path.exists(f): return t, 'cached'
        try: c = run(f'select * from gaiadr4.{t} where source_id in ({ids})', 520)
        except Exception as ex: return t, 'ERR ' + str(ex)[:200].replace('\n', ' ')
        open(f, 'wb').write(c); return t, f'{c.count(b"{0}".replace(b"{0}", b"\n")) - 1} rows'
    with ThreadPoolExecutor(4) as ex:
        for t, m in ex.map(one, TABS): print(f'{t:55s} {m}', flush=True)
