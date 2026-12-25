"""Are the six stars in published lists of white dwarf + main-sequence binaries, UV-excess stars, eclipsing binaries or variable stars?
Cone search (4 arcsec) in named VizieR catalogues, CfA mirror. Control for every catalogue: the position of its own first row
must come back with the same query; a catalogue whose control fails is reported as 'not usable', not as 'star absent'."""
import csv, re, time, requests
V = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
S = {'Kepler-1541': (283.786995, 48.029584), 'TOI-5761': (47.417479, 75.047627), 'TOI-5307': (15.886365, 9.913996),
     'TOI-6493': (112.981409, -49.134757), 'CTOI 290048573': (319.188844, -25.786300), 'TIC 238067278': (104.296155, -51.910199)}
CAT = {'B/vsx/vsx': 'VSX variable stars', 'J/MNRAS/529/3729': 'Shahaf 2024 white dwarfs in Gaia DR3 orbits', 'J/MNRAS/518/2991': 'Shahaf 2023 triage of Gaia DR3 orbits',
       'J/MNRAS/527/6100': 'Nayak 2024 WD+MS', 'J/MNRAS/506/5201': 'Rebassa-Mansergas 2021 WDMS 100 pc', 'J/MNRAS/463/2125': 'Parsons 2016 FGK + WD, UV excess',
       'J/MNRAS/472/4193': 'Rebassa-Mansergas 2017 LAMOST FGK + WD', 'J/ApJ/905/38': 'Ren 2020 AFGK + WD', 'J/AJ/164/126': 'Anguiano 2022 WD binaries, APOGEE-GALEX',
       'J/MNRAS/529/4840': 'Garbutt 2024 WDMS Gaia', 'J/ApJS/258/16': 'Prsa 2022 TESS EBs', 'I/358/veb': 'Gaia DR3 eclipsing binaries', 'I/358/vclassre': 'Gaia DR3 variable classes',
       'J/ApJS/279/50': 'Kostov 2025 TESS EBs', 'J/A+A/652/A120': 'IJspeert 2021 TESS OBA EBs', 'J/MNRAS/522/29': 'Green 2023 TESS ellipsoidals', 'J/ApJ/912/123': 'Justesen 2021 TESS EBs',
       'II/366/catalog': 'ASAS-SN variables', 'J/AJ/156/241': 'ATLAS variables', 'J/ApJS/237/28': 'WISE variables', 'J/ApJS/249/18': 'ZTF variables', 'I/357/tbosb1': 'Gaia DR3 SB1 orbits',
       'II/335/galex_ais': 'GALEX AIS', 'J/AJ/151/68': 'Kirk 2016 Kepler EBs', 'J/ApJS/250/36': 'Bianchi 2020 hot WDs GALEX'}
def ask(**k):
    for i in range(3):
        try:
            r = requests.get(V, params={a.replace('_dot_', '.'): b for a, b in k.items()}, headers={'User-Agent': 'python-requests'}, timeout=90)
            if r.ok: return r.text
        except requests.RequestException: pass
        time.sleep(4)
    return ''
def table(t):                      # data rows of the first table that has any
    for b in re.split(r'(?m)^#Name:', t)[1:]:
        L = [l for l in b.split('\n')[1:] if l.strip() and not l.startswith('#')]
        if len(L) > 3: return [l.split('\t') for l in [L[0]] + L[3:]]
    return []
def cone(c, ra, de, r=4): return table(ask(**{'-source': c, '-c': f'{ra:.6f} {de:+.6f}', '-c.rs': r, '-out.max': 3, '-out.add': '_r'}))
if __name__ == '__main__':
    out = []
    for c, name in CAT.items():
        f = table(ask(**{'-source': c, '-out.max': 1, '-out': '_RAJ2000,_DEJ2000', '-oc.form': 'dec'}))
        ok = False
        if len(f) > 1:
            try: ok = len(cone(c, float(f[1][0]), float(f[1][1]))) > 1
            except ValueError: pass
        hit = {}
        if ok:
            for s, (ra, de) in S.items():
                t = cone(c, ra, de); time.sleep(.35)
                if len(t) > 1: hit[s] = ' '.join(x.strip() for x in t[1])[:160]
        print(f'{c:20s} {name:45s}', 'usable' if ok else 'NOT USABLE', '|', hit or ('none of the six' if ok else ''), flush=True)
        out += [dict(catalogue=c, name=name, usable=ok, star=s, found=s in hit, row=hit.get(s, '')) for s in S]
    with open(__file__.replace('.py', '.csv'), 'w', newline='', encoding='utf-8') as g:
        w = csv.DictWriter(g, list(out[0])); w.writeheader(); w.writerows(out)
