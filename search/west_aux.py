"""Gaia DR4 auxiliary tables for the western shortlist."""
from west import root,folder
import requests,pandas as pd
from concurrent.futures import ThreadPoolExecutor

columns={
    'vari_classifier_feature':'source_id,ls_frequency,ls_frequency_ls_power_g_fov,ls_frequency_fap_log10_g_fov',
    'vari_classifier_result':'source_id,classifier_best_class_name,classifier_best_class_prob,prob_solarlike',
    'dr3_neighbourhood':'*',
    'all_source_rvs':'source_id,rv_median,rv_median_error,rv_median_robust,rv_nb_transits,rv_invalid_reason,vbroad,vbroad_error',
    'ap_xp':'source_id,age_flame,age_flame_lower,age_flame_upper,mass_flame,flags_flame',
    'vari_summary':'source_id,in_vari_yso,in_vari_flaring_star,in_vari_pms_oscillator,in_vari_rotation_modulation',
    'vari_rotation_modulation':'*','vari_yso':'*','nss_multiplicity':'*','vari_rad_vel_statistics':'*',
    'ap_hot':'*','ap_rvs':'*'}
def fetch(name):
    t=pd.read_csv(root/'west_shortlist.csv')
    path=folder/f'aux_{name}.csv'
    if not path.exists():
        ids=','.join(map(str,sorted(t.source_id)))
        q=f'SELECT {columns[name]} FROM gaiadr4.{name} WHERE source_id IN ({ids})'
        r=requests.get('https://gea.esac.esa.int/tap-server/tap/sync',params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=125)
        r.raise_for_status()
        assert b'source_id' in r.content[:10000] and b'VOTABLE' not in r.content[:500],r.text[:200]
        path.write_bytes(r.content)
    print(name,len(pd.read_csv(path)),flush=True)
if __name__=='__main__':
    with ThreadPoolExecutor(3) as pool:list(pool.map(fetch,columns))
