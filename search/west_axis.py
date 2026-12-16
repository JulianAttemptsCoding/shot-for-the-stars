"""Sky offsets projected along and perpendicular to the line joining the two peaks."""
from west import root,folder
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from scipy.stats import fisher_exact
from scipy.spatial import cKDTree

def sky(d):
    return SkyCoord(d.ra,d.dec,unit='deg')
ref=pd.read_csv(root/'six_fields.csv').set_index('seed').loc[[35447,91779]]
cen=SkyCoord(20.44,57.34,unit='deg')
def offsets(t):
    a,b=cen.spherical_offsets_to(sky(t))
    return np.c_[a.deg,b.deg]
p=offsets(ref)
angle=np.arctan2(*(p[0]-p[1])[::-1])
def rotate(xy,theta=angle):
    return xy@np.array([[np.cos(theta),-np.sin(theta)],[np.sin(theta),np.cos(theta)]])
def data(i):
    d=pd.read_csv(folder/f'assoc{i}.csv')
    d['pl']=d.parallax-d.tentative_parallax_bias
    d['pm']=np.hypot(d.pmra+1.15,d.pmdec+1.14)
    d[['east','north']]=offsets(d)
    d[['x','y']]=rotate(offsets(d))
    d['r']=np.hypot(d.x,d.y)
    return d

def profiles():
    rows=[]
    scans=[]
    peaks=[]
    names=pd.read_parquet(folder/'UCC_members.parquet',columns=['Source','name'])
    u=pd.read_csv(folder/'ucc.csv').rename(columns={'RA_ICRS':'ra','DE_ICRS':'dec'})
    u=u[sky(u).separation(cen).deg<3]
    x,y=np.mgrid[-2.2:2.201:.025,-2.2:2.201:.025]
    grid=np.c_[x.ravel(),y.ravel()]
    grid=grid[(np.linalg.norm(grid,axis=1)<2.2)&(np.linalg.norm(grid,axis=1)>.7)]
    directions=angle+np.arange(180)*np.pi/180
    for i in [0,1]:
        d=data(i)
        d['known']=d.source_id.isin(names.Source)
        d['cluster']=sky(d).match_to_catalog_sky(sky(u))[1].deg<.25
        for cut in [.10,.16]:
            for width in [.08,.16]:
                pl=abs(d.pl-.341)<width
                target=(d.pm<cut)&pl
                side=d.pm.between(.22,.36)&pl
                for a in np.arange(-2.4,2.4,.4):
                    m=(d.x>=a)&(d.x<a+.4)&(abs(d.y)<.25)
                    rows.append([i,cut,width,a,sum(m&target),sum(m&side),sum(m&target&d.known)])
                for label,lo,hi in [('inner',.45,1.05),('outer',1.05,2.30),('combined',.45,2.30)]:
                    for mask in [False,True]:
                        use=(d.r>=lo)&(d.r<hi)&(target|side)
                        if mask:use&=~d.cluster&~d.known
                        phi=np.arctan2(d.north[use].values,d.east[use].values)
                        w=np.abs(np.sin(phi[:,None]-directions))<np.sin(np.radians(15))
                        n=w[target[use].values].sum(axis=0)
                        b=w[side[use].values].sum(axis=0)
                        score=(n+.5)/(b+.5)
                        scans.append([i,cut,width,label,int(mask),n[0],b[0],np.median(n),np.median(b),score[0]/np.median(score),sum(score>=score[0]),np.argmax(score)])
                q=offsets(d[target])
                n=cKDTree(q).query_ball_point(grid,.15,return_length=True)
                c=cKDTree(offsets(d[side])).query_ball_point(grid,.15,return_length=True)
                used=np.zeros(len(grid),bool)
                rank=0
                for j in np.argsort(-n,kind='stable'):
                    if used[j]:continue
                    rank+=1
                    from astropy import units as un
                    pos=cen.spherical_offsets_by(grid[j,0]*un.deg,grid[j,1]*un.deg)
                    k,sep,_=pos.match_to_catalog_sky(sky(u))
                    matches=np.linalg.norm(q-grid[j],axis=1)<.15
                    peaks.append([i,cut,width,rank,pos.ra.deg,pos.dec.deg,n[j],c[j],sum(d.known[target].values[matches]),u.Name.iloc[int(k)],np.asarray(sep.deg).item()])
                    used|=np.linalg.norm(grid-grid[j],axis=1)<.32
                    if rank==5:break
    for name,cols,values in [('strip','faint pm window start n side known',rows),('directions','faint pm window region mask n side median median_side contrast ranks_ge best_offset',scans),('outer_peaks','faint pm window rank ra dec n side known nearest degrees',peaks)]:
        a=pd.DataFrame(values,columns=cols.split())
        a.to_csv(root/('west_'+name+'.csv'),index=False,float_format='%.6f')
        if name=='directions':print(a[(a.pm==.10)&(a.window==.08)&(a.faint==0)].round(2).to_string(index=False))
        if name=='outer_peaks':print(a[a['rank']==1].round(3).to_string(index=False))
if __name__=='__main__':profiles()
