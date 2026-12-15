"""Full selection replay. Run from search with optional input directory and draw count."""
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import sys
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import spearmanr
from itertools import combinations
root=Path(__file__).resolve().parent
fields=['outer'+s+'_0_0' for s in ['128_-7','111_-6','136_7','230_-8','244_8','302_-8']]
scales=[(.12,.19,.075),(.22,.27,.095),(.065,.15,.06)]

def unit(r,b):
    r,b=np.radians([r,b])
    return np.stack([np.cos(r)*np.cos(b),np.sin(r)*np.cos(b),np.sin(b)],axis=-1)

def replay(d,sky,motion,known,order):
    records=[]
    for a,w,j in scales:
        v=np.column_stack([sky[order]/a,motion/[w,w,j]])
        tree=cKDTree(v)
        pairs=tree.query_pairs(1.42,output_type='ndarray')
        count=1+np.bincount(pairs.ravel(),minlength=len(v))
        loc=np.flatnonzero(count>=7)
        outer=tree.query_ball_point(v[loc],3.3,return_length=True)
        score=(count[loc]-.04*outer)/np.sqrt(.04*outer+1)
        taken=np.zeros(len(v),bool)
        for i in np.argsort(-score):
            if score[i]<3.4:break
            k=loc[i]
            if taken[k]:continue
            p=v[k]
            for _ in range(3):
                p=np.median(v[tree.query_ball_point(p,1.42)],axis=0)
            ix=tree.query_ball_point(p,1.43)
            taken[tree.query_ball_point(p,2.1)]=True
            if len(ix)<9 or known[ix].any():continue
            rho=spearmanr(d.phot_g_mean_mag.values[ix],d.bp_rp.values[ix],nan_policy='omit').statistic
            if not rho>.64:continue
            pos=unit(np.median(d.ra.values[order[ix]]),np.median(d.dec.values[order[ix]]))
            records.append((k,a,len(ix),score[i],rho,pos,p[3:]*[w,w,j],set(ix)))
    return records

def test(args):
    folder,field,draws=args
    d=pd.read_csv(folder/(field+'.csv')).dropna(subset=['pmra','pmdec','parallax']).reset_index(drop=True)
    sky=np.degrees(unit(d.ra,d.dec))
    motion=d[['pmra','pmdec','parallax']].values
    known=d.source_id.isin(pd.read_parquet(root/'groups/UCC_members.parquet',columns=['Source']).Source).values
    ref=pd.read_csv(root/'six_fields.csv')
    ref=ref[(ref.patch==field)&(ref.n>=9)&(ref.rho>.64)&(ref.matched==0)]
    rng=np.random.default_rng(45327+fields.index(field))
    groups=[np.floor(d.phot_g_mean_mag),np.floor(d.bp_rp.fillna(-50)*3)]
    strata=[]
    for spatial in [False,True]:
        cells=groups+([np.floor(d.dec),np.floor(d.ra*np.cos(np.radians(d.dec.median())))] if spatial else [])
        keys=d.groupby(cells).ngroup().values
        strata.append((keys,np.argsort(keys,kind='stable')))
    out=[]
    for trial in range(draws+1):
        order=np.arange(len(d))
        mode='original'
        if trial:
            local=trial%2
            mode=['field','local'][local]
            keys,ids=strata[local]
            order[ids]=np.argsort(keys+rng.random(len(d)))
            assert np.array_equal(keys[order],keys)
        hits=replay(d,sky,motion,known,order)
        if not trial:
            assert sorted((k,a,n) for k,a,n,*_ in hits)==sorted(zip(ref.seed,ref.scale,ref.n)),field
        # Require distinct, disjoint groups. Count strongest weaker score across all scales.
        best=loose=0.
        for x,y in combinations(hits,2):
            sep=np.degrees(np.linalg.norm(x[5]-y[5]))
            diff=x[6]-y[6]
            if sep<.30 or x[-1]&y[-1]:continue
            value=min(x[3],y[3])
            if sep<=1.5 and np.linalg.norm(diff[:2])<=.30 and abs(diff[2])<=.10:
                loose=max(loose,value)
                if sep<=.8 and np.linalg.norm(diff[:2])<=.15 and abs(diff[2])<=.05:
                    best=max(best,value)
        out.append([field,trial,mode,round((order!=np.arange(len(d))).mean(),5),len(hits),
                    max([x[3] for x in hits],default=0),best,loose])
        if trial%5==0:print(field,trial,len(hits),round(best,2),flush=True)
        pd.DataFrame(out,columns='field trial mode moved hits strongest pair broad'.split()).to_csv(root/'groups'/('replay_'+field+'.csv'),index=False,float_format='%.6f')
    return out

if __name__=='__main__':
    folder=Path(sys.argv[1]) if len(sys.argv)>1 else root/'groups'
    draws=int(sys.argv[2]) if len(sys.argv)>2 else 20
    with ProcessPoolExecutor(max_workers=4) as pool:
        rows=sum(pool.map(test,[(folder,f,draws) for f in fields]),[])
    a=pd.DataFrame(rows,columns='field trial mode moved hits strongest pair broad'.split())
    a.to_csv(root/'west_replay.csv',index=False,float_format='%.6f')
    print(a.groupby('mode')[['moved','hits','strongest','pair','broad']].max())
