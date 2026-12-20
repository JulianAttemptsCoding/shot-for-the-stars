from fields import *
def main():
    sample=pd.read_csv(ROOT/'prior_screen.csv',dtype={'source1':str,'source2':str})
    focus=[sample.loc[i,k] for i in [12,28,15] for k in ['source1','source2']]+['6185430931253573376','258295592268832384']
    ids="("+",".join(focus)+")"
    for name,q in [
      ('extra_d3','SELECT * FROM gaiadr4.dr3_neighbourhood WHERE source_id IN '+ids),
      ('old_source','SELECT source_id,ra,dec,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,ruwe,radial_velocity,radial_velocity_error,phot_g_mean_mag,bp_rp FROM gaiadr3.gaia_source WHERE source_id IN '+ids),
      ('extra_g4','SELECT source_id,ra,dec,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,ruwe,radial_velocity,radial_velocity_error,phot_g_mean_mag,bp_rp FROM gaiadr4.gaia_source WHERE source_id IN '+ids),
      ('extra_resolved','SELECT * FROM gaiadr4.nss_resolved_pair_supp WHERE source_id IN '+ids),
      ('extra_orbits','SELECT * FROM gaiadr4.nss_two_body_orbit WHERE source_id IN '+ids),
      ('old_orbits','SELECT source_id,nss_solution_type,period,period_error FROM gaiadr3.nss_two_body_orbit WHERE source_id IN '+ids)]:
        try:fetch(name,q)
        except Exception as e:print(name,str(e)[:200],flush=True)
if __name__=='__main__':main()
