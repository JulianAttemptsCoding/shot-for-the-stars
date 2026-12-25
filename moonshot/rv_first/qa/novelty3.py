"""Third prior-art pass: has anyone tested DR4 SB1 orbits with velocities left out of the fit, or with the un-rescaled significance, or looked at dwarfs with P < 2 d? usage: python novelty3.py out_dir"""
import sys, re, time, html, requests
Q = ['"Gaia DR4" AND SB1 AND (deblended OR reblended)', '"Gaia DR4" AND "epoch radial velocities" AND orbit', '"Gaia DR4" AND SB1 AND ("held-out" OR "hold-out" OR "left out" OR "cross-validation")', '"Gaia DR4" AND SB1 AND ("rescaled" OR "inflated" OR "underestimated") AND (significance OR errors)', '"Gaia DR4" AND SB1 AND dwarfs AND "short-period"',
     '"Gaia DR4" AND "single-lined" AND "false positive"', '"Gaia DR4" AND "single-lined" AND reliability', '"radial_velocity_status" AND Gaia', '"Gaia DR4" AND "spectroscopic orbits" AND TESS']
k = re.compile(r'SB1|single-lined|spectroscopic (binar|orbit)', re.I); seen = set()
for q in Q:
    for n in range(5):
        try:
            r = requests.get('https://zenodo.org/api/records', params=dict(q=q, sort='newest', size=25), timeout=40)
            if r.status_code == 200: break
        except requests.RequestException: pass
        time.sleep(6 * (n + 1))
    else: print('FAILED', q); continue
    h = r.json()['hits']; print(h['total'], q, flush=True)
    for x in h['hits']:
        m = x['metadata']; t = re.sub(r'\s+', ' ', html.unescape(re.sub('<[^>]+>', ' ', m.get('description', ''))))
        if x['id'] in seen or not k.search(m['title'] + t): continue
        seen.add(x['id']); w = sorted({v.lower() for v in re.findall(r'deblend\w*|reblend\w*|held.out|hold.out|cross.valid\w*|re-?scal\w+|inflat\w+|goodness.of.fit|dwarfs?|spurious|unused', t, re.I)}); print('  ', x['id'], x['created'][:10], m['creators'][0]['name'][:18], '|', m['title'][:105], '|', ', '.join(w)[:110])
    time.sleep(1.5)
