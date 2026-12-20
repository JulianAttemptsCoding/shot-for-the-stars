"""Read public WDSS records near the apparent gaps in three older lists."""
from pathlib import Path
from types import SimpleNamespace
import pandas as pd
import sys
from prior_sources import ROOT,get,coords

sys.path.insert(0,str(ROOT.parent/'wide'))
from supplement import region

def main():
    s=pd.read_csv(ROOT/'prior_screen.csv',dtype={'source1':str,'source2':str})
    d=get().set_index('source_id')
    sub=s[s.nominal & ~s.near_wds & ~s.near_wide & ~s.near_msc]
    path=ROOT/'wdss_check.csv'
    results=[]
    for item in sub.itertuples():
        for star in [item.source1,item.source2]:
            pos=coords(d.loc[[star]],2000)[0]
            r=region(SimpleNamespace(primary=star,ra=pos.ra.deg,dec=pos.dec.deg))
            results.append(dict(row=item.row,**r))
            pd.DataFrame(results).to_csv(path,index=False)
            print(item.row,r['hits60'],round(r['nearest_in_slice'],2),r['record'][:42],flush=True)
if __name__=='__main__':
    main()
