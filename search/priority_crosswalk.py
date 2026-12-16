"""Prepare a one-row-per-star crosswalk for external membership checks."""
import pandas as pd
from priority_inputs import ROOT


def main():
    stars = pd.read_csv(ROOT/'west_shortlist.csv',dtype={'region':str})
    stars = stars.loc[stars.region=='91779', ['source_id','ra','dec','phot_g_mean_mag',
                                             'pmra','pmdec','pl','parallax_error']]
    links = pd.read_csv(ROOT/'priority_members.csv')
    dr3 = links.loc[links.probable_match,['source_id','dr3_source_id']]
    dr2 = pd.read_csv(ROOT/'priority_ward.csv')[['source_id','dr2_id']]
    targets = pd.read_csv(ROOT/'priority_targets.csv')
    t = stars.merge(dr3,on='source_id',validate='1:1').merge(dr2,on='source_id',validate='1:1')
    t['spectroscopy_target'] = t.source_id.isin(targets.source_id)
    assert len(t)==22 and t.spectroscopy_target.sum()==6
    for col in ['source_id','dr3_source_id','dr2_id']:
        assert t[col].dtype=='int64' and t[col].is_unique
    t = t.rename(columns={'source_id':'dr4_source_id','dr2_id':'dr2_source_id',
                          'pl':'corrected_parallax_mas'})
    t.sort_values('phot_g_mean_mag').to_csv(ROOT/'priority_crosswalk.csv',index=False,lineterminator='\n')


if __name__ == '__main__':
    main()
