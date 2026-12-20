"""Check actual Gaia image angles and geometric contamination proxies."""
import zipfile,warnings,io
from astropy.table import Table
from angles import stats
from challenge import *
import requests
URL='https://gea.esac.esa.int/data-server/data'

def acquire():
    sample=pd.read_csv(ROOT/'prior_screen.csv',dtype={'source1':str,'source2':str})
    ids=','.join(sample.loc[i,k] for i in ROWS for k in ['source1','source2'])
    dest=ROOT/'scans/EPOCH_ASTROMETRY.zip'
    dest.parent.mkdir(exist_ok=True)
    if not dest.exists():
        p=dict(ID=ids,RELEASE='Gaia DR4',RETRIEVAL_TYPE='EPOCH_ASTROMETRY',FORMAT='votable',DATA_STRUCTURE='DATAMODEL_STANDARD',USE_ZIP_ALWAYS='true')
        r=requests.get(URL,params=p,timeout=270)
        r.raise_for_status()
        assert r.content[:2]==b'PK'
        dest.write_bytes(r.content)
    return dest

def observations():
    rows=[]
    with zipfile.ZipFile(acquire()) as z:
        for name in z.namelist():
            if not name.endswith('.xml'):continue
            star=name.split('_')[-1].split('.')[0]
            with warnings.catch_warnings():
                warnings.simplefilter('ignore')
                t=Table.read(io.BytesIO(z.read(name)),format='votable')
            for v in t:
                angles=np.ma.array(v['scan_pos_angle']).compressed()
                if not len(angles):continue
                rows.append(dict(source_id=star,transit_id=int(v['transit_id']),measured=float(np.median(angles)),
                     blended=bool(v['blended']),multipeak=bool(v['multipeak'])))
    return pd.DataFrame(rows)

def main():
    o=observations()
    sample=pd.read_csv(ROOT/'prior_screen.csv',dtype={'source1':str,'source2':str})
    vis=pd.read_csv(ROOT/'scan_visits.csv',dtype={'source_id':str})
    t=vis.merge(o,on=['source_id','transit_id'],how='left',validate='1:1')
    t['delta_angle']=abs((t.measured-t.angle+180)%360-180)
    t.to_csv(ROOT/'actual_visits.csv',index=False)
    rows=[]
    for i in ROWS:
        s=sample.loc[i]
        dx=(s.ra2-s.ra1)*np.cos(np.deg2rad((s.dec1+s.dec2)/2))*3600
        dy=(s.dec2-s.dec1)*3600
        for star,own,partner in [(s.source1,s.p1,s.p2),(s.source2,s.p2,s.p1)]:
            row=t[t.source_id==star]
            x=row.dropna(subset=['measured']).sort_values('obs_time_rv').copy()
            angle=np.deg2rad(x.measured.to_numpy())
            xangle=dx*np.cos(angle)-dy*np.sin(angle)
            x['angle']=x.measured
            f=stats(x,own,partner,xangle)
            unflag=x[(x.blended==False)&(x.multipeak==False)]
            period=np.nan
            if len(unflag)>=12:
                period=blind(*(unflag[k].to_numpy() for k in ['obs_time_rv','radial_velocity','radial_velocity_error']))[0]
            rows.append(dict(row=i,star=star,total=len(row),matches=len(x),unflagged=len(unflag),period_clean=period,
               median_abs_delta=x.delta_angle.median(),max_abs_delta=x.delta_angle.max(),**f))
    summary=pd.DataFrame(rows)
    summary.to_csv(ROOT/'actual_angles.csv',index=False)
    print(summary[['row','total','matches','unflagged','period_clean','median_abs_delta','max_abs_delta','scan_cv']].round(5).to_string(index=False))

if __name__=='__main__':
    main()
