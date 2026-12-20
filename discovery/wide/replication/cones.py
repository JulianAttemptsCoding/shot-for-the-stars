"""Read only the frozen cones from the public Gaia DR4 archive."""
import sys
from freeze import OUT,read
import pandas as pd

sys.path.insert(0,str(OUT.parent))
from fetch import COLS,tap


def cones(a):
    all_rows=[]
    for k in range(0,len(a),40):
        group=a.iloc[k:k+40]
        coords=list(zip(group.ra,group.dec))+list(zip(group.ora,group.odec))
        circles=' OR '.join(f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{x:.9f},{y:.9f},0.005))"
                            for x,y in coords)
        query=f"SELECT {COLS} FROM gaiadr4.gaia_source WHERE phot_g_mean_mag<19.5 AND ({circles})"
        path=OUT/f'fields{k//40}.csv'
        if not path.exists():
            tap(query,path)
        b=pd.read_csv(path,dtype={'source_id':str})
        assert set(group.source_id)<=set(b.source_id)
        assert b.source_id.str.fullmatch('[0-9]+').all()
        print('batch',k//40,len(b),flush=True)
        all_rows.append(b)
    return pd.concat(all_rows).drop_duplicates('source_id').reset_index(drop=True)


if __name__=='__main__':
    print(len(cones(read())),'distinct sources')
