"""Comparison tables and duplicate checks, including the published Gaia DR4 physical parameters."""
from verify import *
xp=pd.read_csv(data/'freshap_xp.csv')
hot=pd.read_csv(data/'freshap_hot.csv')
fresh=pd.read_csv(data/'freshgaia_source.csv')
assert not fresh.unreliable_astrometry.any() and not fresh.unreliable_g_photometry.any()
assert set(s.source_id)==set(fresh.source_id) and len(fresh)==16
assert not fresh.ipd_frac_multi_peak.any()
print('GSP-Phot distance and age quantiles',xp[['distance_gspphot','age_gspphot']].quantile([0,.5,1]))
print('Hot star median Av',hot.av_esphs.median(),len(hot))
print('preprint OC 6 modulus converted into pc',10**(1+12.18/5))
print('star overlap, DR3 2MASS table',len(read('mass')))
for name in ['pmra','pmdec','parallax','phot_g_mean_mag']:
    joined=fresh.set_index('source_id').loc[seed.source_id,name]
    assert np.allclose(joined,seed[name])
print('Rechecked the same 16 stars in ESA TAP and Gaia parquet.')
s.merge(xp[['source_id','distance_gspphot','ag_gspphot','age_gspphot','teff_gspphot']],how='left',on='source_id').merge(hot[['source_id','av_esphs','flags_esphs']],how='left',on='source_id').to_csv(out/'properties.csv',index=False)

