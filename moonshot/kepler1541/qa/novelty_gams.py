"""Class of our stars in the GAMS triage catalogue (Shahaf et al. 2026, arXiv:2612.15890; doi 10.5281/zenodo.25026068).
Class III means: neither one main-sequence star nor a close pair of them can be the companion. In the paper P_TR < 0.01 selects class III."""
import csv, io, re, time, requests
T = 'https://tap.gams-triage.org/tap/sync'
IDS = {'Kepler-1541': 2131643641112197888, 'TOI-5761': 548058859427458688, 'TOI-5307': 2581395161599229952, 'TOI-6493': 5505926113861515392,
       'CTOI 290048573': 6803255276634099456, 'TIC 238067278': 5504808387274770944, 'control TOI-6936': 668547707285277440, 'control SLB6': 4763604543604790272}
N = {str(v): k for k, v in IDS.items()}
def q(a):
    e = ''
    for k in range(3):
        try:
            r = requests.post(T, data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=a), headers={'User-Agent': 'python-requests'}, timeout=120)
            if r.status_code == 200 and '<VOTABLE' not in r.text[:300]: return list(csv.DictReader(io.StringIO(r.text)))
            e = re.sub(r'\s+', ' ', re.sub('<[^>]+>', ' ', r.text))[:250]
        except requests.RequestException as x: e = str(x)[:90]
        time.sleep(4)
    print('failed:', e); return []
if __name__ == '__main__':
    R = q(f"select * from gams_dr4.catalog_default where source_id in ({','.join(N)})")
    keep = [k for k in (R[0] if R else {}) if re.search(r'class|p_ms|p_tr|q_min|qmin|m2|m1$|flag_m|solution_type|amrf$|^period|excess', k, re.I)]
    for r in R: print(N[r['source_id']], {k: r[k][:10] for k in keep if r[k] != ''})
    print('not in the catalogue:', [n for s, n in N.items() if s not in {r['source_id'] for r in R}])
    with open(__file__.replace('.py', '.csv'), 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, ['star', 'source_id'] + keep, extrasaction='ignore'); w.writeheader(); w.writerows(dict(r, star=N[r['source_id']]) for r in R)
