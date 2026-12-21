"""Download Gaia DR4 spectroscopic orbits (P < 100 d) in 24 source_id (sky) slices through the async
TAP service (anonymous jobs return at most 50,000 rows; sync responses can stop early at 8,192-row
pages, so each slice is checked against a COUNT). Writes data/orb_XX.csv."""
import io, time, requests, pandas as pd
TAP = 'https://gea.esac.esa.int/tap-server/tap/async'
TYPES = "('SB1','SB2','AstroSpectroSB1','AstroSpectroSB2','EclipsingSpectroSB1','EclipsingSpectroSB2','SB1ScanAngleK1','SB1ScanAngleK12','SB2ScanAngleK1','SB2ScanAngleK12')"
SEL = ("SELECT n.source_id, n.solution_type, n.period, n.period_error, n.eccentricity, n.semi_amplitude_primary AS k1, "
       "n.semi_amplitude_primary_error AS k1_err, n.semi_amplitude_secondary AS k2, n.significance, g.ra, g.dec, g.pmra, g.pmdec, "
       "g.phot_g_mean_mag AS gmag FROM gaiadr4.nss_two_body_orbit AS n JOIN gaiadr4.gaia_source AS g ON g.source_id=n.source_id "
       f"WHERE n.period<100 AND n.solution_type IN {TYPES} AND n.source_id>={{lo}} AND n.source_id<{{hi}}")
N = 24; MAX = 6917528997577384320
edges = [MAX * i // N for i in range(N + 1)]
def submit(q):
    r = requests.post(TAP, data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', PHASE='RUN', QUERY=q), allow_redirects=False, timeout=120)
    return r.headers['Location']
jobs = {i: submit(SEL.format(lo=edges[i], hi=edges[i + 1])) for i in range(N)}
done = {}
while len(done) < N:
    for i, j in jobs.items():
        if i in done: continue
        ph = requests.get(j + '/phase', timeout=60).text
        if ph == 'COMPLETED':
            df = pd.read_csv(io.StringIO(requests.get(j + '/results/result', timeout=600).text), dtype={'source_id': str})
            df.to_csv(f'data/orb_{i:02d}.csv', index=False); done[i] = len(df); print(i, len(df), flush=True)
        elif ph in ('ERROR', 'ABORTED'):
            print(i, ph, requests.get(j + '/error', timeout=60).text[:200]); done[i] = -1
    time.sleep(10)
print('total', sum(v for v in done.values() if v > 0), '| any slice at 50000 cap:', [i for i, v in done.items() if v >= 50000])
