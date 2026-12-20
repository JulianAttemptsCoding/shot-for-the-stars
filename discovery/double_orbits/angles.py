from scan_region import fetch_scans
from challenge import *
def orientation(data):
    scan=fetch_scans()
    sky=get().set_index('source_id')
    target=sky.loc[data.source_id]
    options=[]
    for f in (1,2):
        a=scan.sort_values(f'bjd_fov{f}').reset_index(drop=True)
        b=a[f'bjd_fov{f}'].to_numpy()
        time=data.obs_time_rv.to_numpy()
        ix=np.clip(np.searchsorted(b,time),1,len(b)-1)
        ix=np.where(abs(b[ix]-time)<abs(b[ix-1]-time),ix,ix-1)
        err=(b[ix]-time)*86400
        dx=(a[f'ra_fov{f}'].to_numpy()[ix]-target.ra.to_numpy())*np.cos(np.radians(target.dec.to_numpy()))
        dy=a[f'dec_fov{f}'].to_numpy()[ix]-target.dec.to_numpy()
        sep=np.hypot(dx,dy)
        angle=a[f'scan_angle_fov{f}'].to_numpy()[ix]
        options.append(np.column_stack((err,sep,angle,np.full(len(data),f))))
    u,v=options
    best=np.where((((data.transit_id.to_numpy(np.int64)>>15)&3)==0)[:,None],u,v)
    tab=data.copy()
    tab[['dt_s','offset_deg','angle','fov']]=best
    tab['encoded']=1+((tab.transit_id.to_numpy(np.int64)>>15)&3)
    return tab

def stats(series,p,partner,xangle):
    t=series.obs_time_rv.to_numpy()
    dy=series.radial_velocity_error.to_numpy()
    y=series.radial_velocity.to_numpy()
    scan=design(series.angle.to_numpy(),360)
    own=design(t,p)
    other=design(t,partner)
    ones=np.ones_like(t)[:,None]
    both=np.column_stack((scan,own[:,1:]))
    group=groups(t)
    # Fixed maximum extent for time-binned data, even in long observing trains.
    block=np.zeros(len(t),int)
    g=0
    t0=t[0]
    for i,s in enumerate(t):
        if s-t0>.25:
            g+=1
            t0=s
        block[i]=g
    def compress(v):
        return [np.average(v[block==a],weights=dy[block==a]**-2) for a in np.unique(block)]
    short,_,_,_=blind(np.array(compress(t)),np.array(compress(y)),np.array([1/np.sqrt(np.sum(dy[block==a]**-2)) for a in np.unique(block)]))
    def cv(x):
        pred=np.zeros(len(t))
        for g in np.unique(group):
            mask=group!=g
            c,_=linear(x[mask],y[mask],dy[mask])
            pred[~mask]=x[~mask]@c
        return np.sum(((y-pred)/dy)**2)
    null=cv(ones)
    row=dict(orbit_cv=1-cv(own)/null,scan_cv=1-cv(scan)/null,partner_cv=1-cv(other)/null,
             scan_orbit_cv=1-cv(both)/null,quarter_day_period=short,quarter_groups=len(np.unique(block)))
    # How much residual variance after fitting only the scan angle is recovered by the orbit?
    row['partial_orbit_R2']=1-linear(both,y,dy)[1]/linear(scan,y,dy)[1]
    d=np.abs(xangle)
    for limit in [1,2,3]:
        keep=d>limit
        row[f'n_gt{limit}']=keep.sum()
        if keep.sum()>=12:
            row[f'p_gt{limit}']=blind(t[keep],y[keep],dy[keep])[0]
    return row

def main():
    sample=pd.read_csv(ROOT/'prior_screen.csv',dtype={'source1':str,'source2':str})
    all_times=pd.concat([pd.read_csv(ROOT/'epochs'/f'p{i:02d}.csv',dtype={'source_id':str}) for i in ROWS],ignore_index=True)
    scan=orientation(all_times)
    assert (scan.fov==scan.encoded).all() and scan.dt_s.abs().max()<6 and scan.offset_deg.max()<1.15
    rows=[]
    angles=[]
    for i in ROWS:
        s=sample.loc[i]
        dx=(s.ra2-s.ra1)*np.cos(np.deg2rad((s.dec1+s.dec2)/2))*3600
        dy=(s.dec2-s.dec1)*3600
        a,b=[scan.loc[(scan.source_id==star)&uses(scan)].sort_values('obs_time_rv').copy() for star in [s.source1,s.source2]]
        for v,own,partner in [(a,s.p1,s.p2),(b,s.p2,s.p1)]:
            ang=np.deg2rad(v.angle.to_numpy())
            v['along']=dx*np.sin(ang)+dy*np.cos(ang)
            v['across']=dx*np.cos(ang)-dy*np.sin(ang)
            angles.append(v)
            rows.append(dict(row=i,star=v.source_id.iloc[0],**stats(v,own,partner,v.across.to_numpy())))
        ix,iy=np.where(np.abs(a.obs_time_rv.to_numpy()[:,None]-b.obs_time_rv.to_numpy())*86400<50)
        dt=((b.transit_id.to_numpy()[iy]>>17)-(a.transit_id.to_numpy()[ix]>>17))*.0002048
        pred=a.along.to_numpy()[ix]
        diff=dt*59.9641857803-pred
        print(i,'shared scans',len(dt),'correlation',round(np.corrcoef(dt,pred)[0,1],6),'MAD arcsec',np.median(abs(diff)))
    pd.DataFrame(rows).to_csv(ROOT/'scan_check.csv',index=False)
    pd.concat(angles).to_csv(ROOT/'scan_visits.csv',index=False)
if __name__=='__main__':
    main()
