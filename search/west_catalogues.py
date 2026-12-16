"""Prior-work screen using Gaia neighbourhoods and independent cone searches."""
from west_literature import catalogues,folder,root
from west_members import sky
from astropy.coordinates import SkyCoord
from pathlib import Path
import pandas as pd
import io

def tables(f):
    for block in f.read_text(encoding='utf8').split('#Name: ')[1:]:
        name=block.splitlines()[0].strip()
        lines=[l for l in block.splitlines()[1:] if l and not l.startswith('#')]
        if not lines:continue
        a=pd.read_csv(io.StringIO('\n'.join([lines[0]]+lines[3:])),sep='\t',dtype=str)
        assert '_RAJ2000' in a and len(a)<20000
        yield name,a

def run():
    t=pd.read_csv(root/'west_shortlist.csv')
    dr=pd.read_csv(folder/'aux_dr3_neighbourhood.csv')
    assert set(t.source_id)==set(dr.source_id)
    u=pd.read_parquet(folder/'UCC_members.parquet',columns=['Source','name'])
    dr=dr.merge(u,left_on='dr3_source_id',right_on='Source',how='left').drop(columns='Source')
    dr.sort_values(['source_id','angular_distance']).to_csv(root/'west_links.csv',index=False)
    print('UCC hits',dr.name.dropna().tolist())
    rows=[]
    hits=[]
    for k in catalogues:
        f=folder/('lit_'+k.replace('/','_')+'.tsv')
        blocks=list(tables(f))
        if not blocks:rows.append([k,0,0,0,0])
        for name,a in blocks:
            coords=SkyCoord(a._RAJ2000.astype(float),a._DEJ2000.astype(float),unit='deg')
            idx,sep,_=sky(t).match_to_catalog_sky(coords)
            linked=0
            for col in ['Source','GaiaDR3','GaiaEDR3']:
                if col in a:
                    linked=max(linked,sum(dr.dr3_source_id.astype(str).isin(a[col].str.strip())))
            rows.append([name,len(a),sum(sep.arcsec<2),sum(sep.arcsec<5),linked])
            for j in (sep.arcsec<5).nonzero()[0]:
                obj=a.iloc[idx[j]]
                key=next((obj[c] for c in ['Cluster','Name','Class','ID','ASASSN-V'] if c in a),'')
                hits.append([name,t.source_id.iloc[j],sep.arcsec[j],key.strip()])
    out=pd.DataFrame(rows,columns='catalogue rows within2 within5 linked_ids'.split())
    out.to_csv(root/'west_lit_counts.csv',index=False)
    h=pd.DataFrame(hits,columns='catalogue source_id arcsec identifier'.split())
    h.to_csv(root/'west_lit_matches.csv',index=False,float_format='%.5f')
    print(out[out.within5+out.linked_ids>0].to_string(index=False))
    print(h[h.arcsec<2].round(3).to_string(index=False)[:600])
if __name__=='__main__':run()
