"""Compare conditional sky densities at fixed positions, training only on bright stars."""
from west_members import sample,root,sky
import pandas as pd
import numpy as np
from scipy.spatial import cKDTree
from astropy.coordinates import SkyCoord

origin=SkyCoord(20.44,57.34,unit='deg')
def xy(d):
    x,y=origin.spherical_offsets_to(sky(d))
    return np.c_[x.arcmin,y.arcmin]
ref=pd.read_csv(root/'six_fields.csv').set_index('seed').loc[[35447,91779]]
centres=xy(ref)
mid=centres.mean(axis=0)
direction=centres[0]-mid
direction/=np.linalg.norm(direction)
d=sample()
d=d[d.r<45].copy()
seeds=pd.read_csv(root/'six_candidates.csv')
ids=seeds[seeds.seed.isin([35447,91779,35428,91814])].source_id

def patterns(points):
    along=(points-mid)@direction
    across=(points-mid)@np.array([-direction[1],direction[0]])
    ans={}
    for width in [3,5,8,12,16,22]:
        for length in [12,16,22,30,42,60]:
            if length<width:continue
            ans['one',length,width]=np.exp(-.5*((along/length)**2+(across/width)**2))
        ans['two',0,width]=sum(np.exp(-.5*np.sum(((points-c)/width)**2,axis=1)) for c in centres)
    for length in [16,22,30]:
        for width in [3,5,8,12]:
            value=np.zeros(len(points))
            for c in centres:
                delta=points-c
                value+=np.exp(-.5*((delta@direction/length)**2+(delta@np.array([-direction[1],direction[0]])/width)**2))
            ans['twin_elongated',length,width]=value
    return ans

def fit(radius,window,background):
    bright=d.phot_g_mean_mag<18.5
    good=(d.pm<radius)
    if window:
        good&=(abs(d.pl-.341)<np.maximum(.08,2*d.parallax_error))
    training=good&bright
    omitted=training&~d.source_id.isin(ids)
    tests=[training,omitted,good&~bright]
    positions=xy(d)
    g=np.arange(-45,45,.6)+.3
    x,y=np.meshgrid(g,g)
    grid=np.c_[x.ravel(),y.ravel()]
    grid=grid[np.linalg.norm(grid,axis=1)<45]
    dens=patterns(positions)
    uniform=patterns(grid)
    normal=[]
    for test in [bright,~bright]:
        weight=np.ones(len(grid))
        if background=='local':
            # Approximate spatial selection with a 9 arcmin smoothed sideband.
            q=positions[(d.pm.between(.22,.4))&test]
            cnt=cKDTree(q).query_ball_point(grid,9,return_length=True)
            area=cKDTree(grid).query_ball_point(grid,9,return_length=True)
            weight=(cnt+1)/area
        normal.append({key:np.average(arr,weights=weight) for key,arr in uniform.items()})
    fractions=np.arange(0,1,.01)
    for model in ['one','two','twin_elongated']:
        best=(-np.inf,None)
        for k,v in dens.items():
            if k[0]!=model:continue
            ratio=v[training]/normal[0][k]
            ll=np.log1p(fractions[:,None]*(ratio-1)).sum(axis=1)
            if max(ll)>best[0]:best=max(ll),k
        key=best[1]
        for label,mask in zip(['training','omit_seeds','faint'],tests):
            ratio=dens[key][mask]/normal[int(label=='faint')][key]
            ll=np.log1p(fractions[:,None]*(ratio-1)).sum(axis=1)
            j=np.argmax(ll)
            # Fit widths again to bound any advantage from transferring the shape.
            flex=[]
            for k,v in dens.items():
                if k[0]==model:
                    r=v[mask]/normal[int(label=='faint')][k]
                    flex.append(np.log1p(fractions[:,None]*(r-1)).sum(axis=1).max())
            yield [radius,window,background,*key,label,len(ratio),fractions[j],ll[j],max(flex)]

if __name__=='__main__':
    rows=[row for radius in [.10,.16,.20] for window in [0,1] for background in ['flat','local'] for row in fit(radius,window,background)]
    out=pd.DataFrame(rows,columns='pm window background model length width sample n fraction log_gain refit'.split())
    out.to_csv(root/'west_shape.csv',index=False,float_format='%.5f')
    print(out[(out.pm==.16)&(out.background=='local')].round(2).to_string(index=False))
