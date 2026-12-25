"""Gaia DR4 has its own flag for white-dwarf companions of astrometric orbits:
gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0.white_dwarf_candidate ("Whether the companion is a white dwarf candidate").
Print it for our six stars; controls: counts of the flag in the whole table, and self-lensing white dwarfs published in Dec 2026."""
import csv, io, re, time, requests
T = 'https://gea.esac.esa.int/tap-server/tap/sync'; TAB = 'gaiadr4.nss_orbital_alternative_validation_criteria_k1_a0'
IDS = {'Kepler-1541': 2131643641112197888, 'TOI-5761': 548058859427458688, 'TOI-5307': 2581395161599229952, 'TOI-6493': 5505926113861515392,
       'CTOI 290048573': 6803255276634099456, 'TIC 238067278': 5504808387274770944,
       'control TOI-6936 (white dwarf, Motherway 2026)': 668547707285277440, 'control SLB6 (white dwarf, Kawahara 2026)': 4763604543604790272}
N = {str(v): k for k, v in IDS.items()}
def q(a):
    e = ''
    for k in range(4):
        try:
            r = requests.post(T, data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=a), headers={'User-Agent': 'python-requests'}, timeout=170)
            if r.status_code == 200: return list(csv.DictReader(io.StringIO(r.text)))
            e = re.sub(r'\s+', ' ', re.sub('<[^>]+>', ' ', r.text))[:200]
        except requests.RequestException as x: e = str(x)[:90]
        time.sleep(8)
    print('failed:', e); return []
C = 'source_id,solution_type,solution_origin,white_dwarf_candidate,tier,strict_sample,gold_sample,p_dark,c_bright,m2_dark,m1_g_rp_eem,gaia_candidate_id'
R = q(f"select {C} from {TAB} where source_id in ({','.join(N)})")
for r in R: print(N[r['source_id']], {k: v[:12] for k, v in r.items() if k != 'source_id'})
print('not in the table:', [n for s, n in N.items() if s not in {r['source_id'] for r in R}])
K = q(f'select white_dwarf_candidate, count(*) as n from {TAB} group by white_dwarf_candidate'); print('flag counts', [dict(k) for k in K])
with open(__file__.replace('.py', '.csv'), 'w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, ['star'] + C.split(',')); w.writeheader(); w.writerows(dict(r, star=N[r['source_id']]) for r in R)
