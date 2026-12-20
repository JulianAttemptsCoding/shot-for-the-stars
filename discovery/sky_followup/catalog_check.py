"""Record public prior reports and Gaia Apsis products by position/ID."""
from sources import sample,cone,get,gaia,raw
r=sample.iloc[3]
def check():
    for tag,src in [('optical','II/366,J/ApJS/249/18,J/ApJS/258/16'),('vsx','B/vsx/vsx'),('ztf','J/ApJS/249/18'),('asas','II/366'),('tess','J/ApJS/258/16')]:
        try:
            p=cone(r,tag+'-',src,12)
            print(tag,[l[:225] for l in p.read_text().splitlines() if l.strip() and (l.strip()[0].isdigit() or 'Error=' in l or l.startswith('#Name'))])
        except Exception as e: print(e)
    for tb in ['ap_xp','ap_rvs','ap_emission','ap_xp_supp','vari_summary','gaia_source']:
        q=f"select * from gaiadr4.{tb} where source_id in ({r.source_id},{sample.iloc[7].source_id})"
        try: gaia('pair_'+tb,q)
        except Exception as e: print(e)
    for m in ('simbad.cfa.harvard.edu','simbad.cds.unistra.fr'):
        try:
            query=f"SELECT b.main_id,b.otype,b.ra,b.dec,b.nbref,b.oid FROM basic as b WHERE 1=CONTAINS(POINT('ICRS',b.ra,b.dec),CIRCLE('ICRS',{r.ra},{r.dec},0.004))"
            p=get('simbad.csv',f'https://{m}/simbad/sim-tap/sync',dict(request='doQuery',lang='adql',format='csv',query=query),timeout=15)
            print(p.read_text()[:250])
            break
        except Exception as e: print(e)
    try:
        print(get('villanova.html','https://tessebs.villanova.edu/394614330',timeout=20))
    except Exception as e: print(e)
if __name__=='__main__': check()
