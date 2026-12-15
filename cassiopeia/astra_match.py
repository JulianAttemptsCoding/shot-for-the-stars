from velocities import pd,sky,s,q,g,r,z,data,out
d=pd.read_csv(data/'astra.csv')
assert len(d)==50
rows=[]
for group,stars in [('seed',s),('expanded',q),('bright',(g[(r<6)&(z<2.5)&(g.ruwe<1.45)&(g.phot_g_mean_mag<18.5)]))]:
    i,dist,_=sky(stars).match_to_catalog_sky(sky(d))
    rows.append([group,len(stars),len(d),min(dist.arcsec),sum(dist.arcsec<2),stars.source_id.isin(d.gaia_dr3_source_id).sum()])
summary=pd.DataFrame(rows,columns='selection n cone_rows nearest_arcsec positional_matches_2arcsec same_id'.split())
print(summary.to_string(index=False))
summary.to_csv(out/'sdss19.csv',float_format='%.4f',index=False)
