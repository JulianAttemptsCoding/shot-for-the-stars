"""Fixed-clock test using ASAS-3 V-band records. See protocol.md."""
import contextlib
import io
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord,get_body_barycentric
from astropy.time import Time
from astropy.constants import c

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]))
import timing_clock as tc
sys.path.insert(0,str(tc.TRAIN))
import timing
timing.C=str(tc.TRAIN/'../../search/groups/alias_454543162_')
TARGET=SkyCoord(171.9493514,-72.1907623,unit="deg")


def load(name):
    dest=HERE/(name+".txt")
    if not dest.exists():
        import requests
        url="https://www.astrouw.edu.pl/cgi-asas/asas_cgi_get_data?"+name+",asas3"
        r=requests.get(url,timeout=65)
        r.raise_for_status()
        assert b"HJD" in r.content
        dest.write_bytes(r.content)
    lines=dest.read_text(encoding="latin1").splitlines()
    data=[]
    for line in lines:
        if line.startswith("#dataset="):
            field=line.split()[-1]
        if line.startswith("#ra="):
            ra=float(line.split()[1])*15.
        if line.startswith("#dec="):
            dec=float(line.split()[1])
        if line.startswith("#") and "HJD" in line and "MAG_0" in line:
            header=line[1:].split()
        if line.strip() and not line.startswith("#"):
            vals=line.split()
            assert len(vals)==len(header)
            data.append(dict(zip(header,vals),field=field,ra=ra,dec=dec))
    assert len(data)==sum(int(x.split()[-1]) for x in lines if x.startswith("#ndata="))
    df=pd.DataFrame(data)
    for k in ("HJD","MAG_0","MAG_1","MER_0","MER_1"):
        df[k]=df[k].astype(float)
    df["sep"]=TARGET.separation(SkyCoord(df.ra,df.dec,unit="deg")).arcsec
    return df


def dates(df):
    # ASAS HJD minus 2450000. Assume UTC. The heliocentric correction
    # already contains the Earth-Sun term. Add only Sun-SSB and clock terms.
    t=Time(df.HJD.to_numpy()+2450000,format="jd",scale="utc")
    solar=(get_body_barycentric("sun",t.tdb).xyz.T@tc.TARGET/c).to_value("day")
    df["btjd"]=t.tdb.jd-2457000+solar
    with contextlib.redirect_stdout(io.StringIO()):
        m=tc.original()
    cycles=np.rint((df.btjd-m['lin'][0])/m['lin'][1]).astype(int).to_numpy()
    forecasts=tc.predict(m,cycles)
    for label in ['linear','quadratic','circular']:
        df[label]=forecasts[label+"_btjd"].to_numpy()
    df["cycle"]=cycles
    return df


def clean(raw,col=0,grades="AB"):
    d=raw.copy()
    d["mag"]=d["MAG_"+str(col)]
    d=d[d.GRADE.isin(list(grades)) & d.mag.between(9,15)].copy()
    d=d[(d.mag-d.groupby("field").mag.transform("median")).abs()<.30]
    d=d[d.groupby("field").mag.transform("size")>=10]
    d=d[(d.btjd-d.linear).abs()<.88].copy()  # identical mask for the secondary eclipse
    return d.reset_index(drop=True)


def residualize(arr,groups):
    a=np.asarray(arr).copy()
    for ix in groups:
        a[ix]-=np.mean(a[ix],axis=0)
    return a


def compare(tag,d,tpl,shift=0.,run_tests=False):
    groups=list(d.groupby("field").indices.values())
    y=residualize(d.mag,groups)
    # The common primary template is fixed. Outside contact set its depth to zero.
    clocks=["linear","quadratic","circular"]
    dt=d.btjd.to_numpy()[:,None]+shift/1440-d[clocks].to_numpy()
    model=np.where(abs(dt)<.075,-2.5*np.log10(tpl(np.abs(dt))),0.)
    model=np.maximum(0,model)
    model/=float(-2.5*np.log10(tpl(0.)))
    x=residualize(model,groups)
    off=(abs(dt)>.10).all(axis=1)
    noise=1.4826*np.median(abs(y[off]-np.median(y[off])))
    assert noise>0
    xx=(x*x).sum(axis=0)
    scores=(y@x)/np.sqrt(xx)/noise
    depth=(y@x)/xx
    gain=np.maximum(0,scores)**2
    nights=np.floor(d.HJD.to_numpy()).astype(int)
    visits=[len(set(nights[m>.15])) for m in model.T]
    print(tag,len(y),"noise",round(noise,4),"nights",visits,"depth",depth.round(4),
          "score",scores.round(2),"chi2 gain",gain.round(2))
    result=dict(test=tag,rows=len(y),noise=noise)
    for i,key in enumerate(clocks):
        result.update({key+"_nights":visits[i],key+"_depth":depth[i],key+"_score":scores[i]})
    if run_tests:
        # Remove one night at a time, re-centering each field exactly.
        keep=[]
        for n in np.unique(nights[(model>.02).any(axis=1)]):
            use=nights!=n
            bins=[np.flatnonzero(d.field.to_numpy()[use]==f) for f in d.field.unique()]
            xx0=residualize(x[use],bins)
            yy=residualize(y[use],bins)
            g=np.maximum(0,yy@xx0)**2/np.sum(xx0**2,axis=0)/noise**2
            keep.append(g[2]-g[1])
        print("omit-night circular minus quadratic gain range",np.round([min(keep),max(keep)],2))
        rng=np.random.default_rng(454543162)
        # Empirical noise resampled from outside all three windows.
        # This trial assumes independent residuals and is optimistic.
        sims=rng.choice(y[off]-np.mean(y[off]),size=(2048,len(y)),replace=True)
        dots=sims@x
        q=dots/np.sqrt(xx)/noise
        print("95 percent null maximum score",np.round(np.quantile(q.max(axis=1),.95),3))
        for amp in [.04,.08]:
            for j in [1,2]:
                z=(dots+amp*(x[:,j]@x))/np.sqrt(xx)/noise
                success=(z.argmax(axis=1)==j)&(z[:,j]>np.quantile(q.max(axis=1),.95))
                print("injection mag",amp,clocks[j],success.sum(),"/ 2048")
        d=d.copy()
        assert np.array_equal(d.mag,d.MAG_0)
        d["centered"]=y
        simple=d.mag-d.groupby("field").mag.transform("median")
        for j,key in enumerate(clocks):
            subset=simple[np.abs(dt[:,j])<30./1440.]
            print(key,"30-minute core",len(subset),round(float(subset.median()),4))
        for j,k in enumerate(clocks):
            d[k+"_fraction"]=model[:,j]
        d.to_csv(HERE/"tested.csv",index=False)
    return result


def main():
    control=load("052650-8135.1")
    assert len(control)==1274
    t=pd.concat([load(n) for n in ("112748-7211.4","112749-7211.4")])
    print("returned",len(t),"fields",t.groupby("field").sep.agg(['size','min','max']).round(2))
    close=t[t.sep<8].copy()
    dup=close.groupby(["field","FRAME"]).HJD.agg(["min","max"])
    assert (dup["max"]-dup["min"]).max()<.001
    d=close.sort_values("sep").drop_duplicates(["field","FRAME"]).sort_values("HJD")
    print("within 8 arcsec, unique frames, range",len(close),len(d),d.HJD.min(),d.HJD.max())
    d=dates(d.reset_index(drop=True).copy())
    with contextlib.redirect_stdout(io.StringIO()):
        _,tpl=timing.run("cut")
    base=clean(d)
    mid=base.HJD.median()
    results=[compare("main",base,tpl,run_tests=True)]
    for tag,q in [('aperture1',clean(d,1)),('gradeA',clean(d,0,'A')),
                  ('early',base[base.HJD<mid]),('late',base[base.HJD>=mid]),
                  ('group',base[base.HJD.diff().fillna(1)>.02])]:
        results.append(compare(tag,q.reset_index(drop=True),tpl))
    for shift in [-2,2]:
        results.append(compare("shift"+str(shift),base,tpl,shift))
    pd.DataFrame(results).to_csv(HERE/"scores.csv",index=False)


if __name__=="__main__":
    main()
