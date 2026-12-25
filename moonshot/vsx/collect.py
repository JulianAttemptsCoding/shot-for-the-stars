"""Step 2: one list of every star in the project's existing tables that showed eclipses (or other clear periodic variation).
No new search is run here. Output: .moonshot-local/vsx/collected.csv (one row per Gaia DR4 source, with where it came from).
Run from the worktree root."""
import pandas as pd, numpy as np
B = 'moonshot/'; rows = []
def add(d, origin, **cols):
    for r in d.itertuples(index=False):
        rows.append(dict(source_id=int(r.source_id), origin=origin, **{k: getattr(r, v) if isinstance(v, str) and hasattr(r, v) else v for k, v in cols.items()}))
# 1. front-eclipse search, P 30-300 d: 316 candidates; `new` = in none of the catalogues checked then; vetting result for those
f = pd.read_csv(B + 'selflens/front_known.csv'); v = pd.read_csv(B + 'selflens/lowmass_vet.csv').drop_duplicates('source_id').set_index('source_id')
f['vet'] = v.verdict.reindex(f.source_id).values
add(f, 'selflens/front', P='P', G='G', depth_ppm='depth', nev='nhit', vet='vet')
# 2. occultation search, P 30-300 d: 78 pairs; 30 were vetted
k = pd.read_csv(B + 'selflens/eb_known.csv'); w = pd.read_csv(B + 'selflens/eb_vet.csv').set_index('source_id')
k['vet'] = ['eb_vet: fail' if g in (3329562620430755712, 6070462898783268480) else 'eb_vet: ok' if g in w.index else '' for g in k.source_id]
k['dep'] = k[['front', 'back']].max(axis=1); k['one'] = np.nan
add(k, 'selflens/back', P='P', G='G', depth_ppm='dep', nev='one', vet='vet')
# 3. wd_rvfirst, P 0.8-60 d: strong repeated dips at a Gaia-predicted conjunction. Two routes: >=4 events (leave-one-out z), or few events but a deep dip
s = pd.concat([pd.read_csv(B + f'wd_rvfirst/search_results{x}.csv').assign(set=x or '_short') for x in ('', '_deep', '_long', '_red', '_rest')])
many = ((s.floo_ppm > 1000) & (s.floo_z > 8)) | ((s.loo_ppm > 1000) & (s.loo_z > 8))
few = (s.nev < 4) & ((s.front_ppm > 4000) & (s.z_front > 12) | (s.behind_ppm > 4000) & (s.z_behind > 12)) & (s.best_phase.abs() < .08)
s = s[many | few].copy(); s['dep'] = s[['floo_ppm', 'loo_ppm']].max(axis=1).fillna(s[['front_ppm', 'behind_ppm']].max(axis=1)); s['vet'] = np.where(many.loc[s.index][:len(s)] if False else s.nev >= 4, 'repeat dips', 'few events')
s = s.sort_values('nev', ascending=False).drop_duplicates('source_id')
add(s, 'wd_rvfirst', P='P', G='G', depth_ppm='dep', nev='nev', vet='vet')
# 4. single objects described in READMEs
for g, P, why in ((5504808387274770944, np.nan, 'TIC 238067278 white-dwarf eclipse (wd_rvfirst/CANDIDATE.md)'), (5996887295822366976, 2.75, 'spotted K dwarf (hidden_wd/README.md)')):
    rows.append(dict(source_id=g, origin='single', P=P, vet=why))
d = pd.DataFrame(rows); print(d.origin.value_counts().to_dict())
o = d.sort_values('origin').groupby('source_id').agg(origin=('origin', '+'.join), P=('P', 'first'), G=('G', 'first'), depth_ppm=('depth_ppm', 'max'), nev=('nev', 'max'), vet=('vet', lambda x: ' ; '.join(sorted({str(y) for y in x if str(y) not in ('', 'nan')})))).reset_index()
# coordinates and orbit from the project's Gaia target tables
cols = ['source_id', 'ra', 'dec']
T = pd.concat([pd.read_csv(B + p, usecols=lambda c: c in cols) for p in ('selflens/targets_front.csv', 'selflens/targets_back.csv', 'wd_rvfirst/targets_sel.csv', 'wd_rvfirst/targets_long.csv', 'wd_rvfirst/targets_red.csv', 'wd_rvfirst/targets_rest.csv', 'wd_rvfirst/targets_wide.csv')]).drop_duplicates('source_id').set_index('source_id')
o['ra'] = T.ra.reindex(o.source_id).values if 'ra' in T else np.nan; o['dec'] = T.dec.reindex(o.source_id).values if 'dec' in T else np.nan
o.to_csv('.moonshot-local/vsx/collected.csv', index=False); print('distinct stars', len(o), '| without coordinates', o.ra.isna().sum()); print(o.groupby('origin').size().to_string())
