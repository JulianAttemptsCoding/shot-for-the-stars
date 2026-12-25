"""Are the six stars listed in Gaia DR4 tables of compact companions, eclipsing binaries, transit or planet candidates?
Read-only ADQL queries. Control: each table is also asked for a few of its own rows, so an empty answer means 'not in the table'."""
import csv, io, re, sys, time, requests
T = 'https://gea.esac.esa.int/tap-server/tap/sync'
IDS = {'Kepler-1541': 2131643641112197888, 'TOI-5761': 548058859427458688, 'TOI-5307': 2581395161599229952, 'TOI-6493': 5505926113861515392,
       'CTOI 290048573': 6803255276634099456, 'TIC 238067278': 5504808387274770944}
N = {str(v): k for k, v in IDS.items()}
def q(a):
    for k in range(4):
        try:
            r = requests.post(T, data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=a), headers={'User-Agent': 'python-requests'}, timeout=150)
            if r.status_code == 200: return list(csv.DictReader(io.StringIO(r.text)))
            e = re.sub(r'\s+', ' ', re.sub('<[^>]+>', ' ', r.text))[:200]
        except requests.RequestException as x: e = str(x)[:100]
        time.sleep(8)
    print('  query failed:', e); return None
L = ','.join(N)
out = []
for t in sys.argv[1:] or ['vari_compact_companion', 'nss_masses', 'nss_masses_supp', 'vari_eclipsing_binary', 'vari_planetary_transit', 'gaia_exoplanet_candidates',
                          'nss_two_body_orbit', 'nss_two_body_orbit_supp', 'nss_non_linear_spectro', 'nss_vim_fl']:
    R = q(f'select * from gaiadr4.{t} where source_id in ({L})')
    C = q(f'select top 2 source_id from gaiadr4.{t}')
    print(f'## {t}: {None if R is None else len(R)} rows on our stars; control rows {None if C is None else len(C)}', flush=True)
    for r in R or []:
        d = {k: v for k, v in r.items() if v not in ('', None) and not re.search('corr_vec|solution_id|bit_index', k)}
        keep = {k: v[:22] for k, v in d.items() if re.search(r'nss_solution_type|^period$|eccentricity$|semi_amplitude_primary$|^m[12]|fluxratio|dark|white|compact|class|best|global_rank|name|candidate|disposition|status|flag|t_periastron|arg_peri|combination|inclination$', k)}
        print('  ', N[r['source_id']], keep if keep else list(d)[:12]); out.append(dict(table=t, star=N[r['source_id']], source_id=r['source_id'], values=str(d)[:3000]))
with open(__file__.replace('.py', '.csv'), 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, ['table', 'star', 'source_id', 'values']); w.writeheader(); w.writerows(out)
