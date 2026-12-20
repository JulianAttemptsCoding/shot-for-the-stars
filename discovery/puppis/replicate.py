"""Two-stage z replication. Run with 'select' followed by 'score'."""
import hashlib
import sys
import numpy as np
import pandas as pd
from measure import A,B,ROOT,MASKS,read,project,center,measure,vector

FRAMES = pd.read_csv(ROOT/"warp.txt",sep=r"\s+")
FRAMES = FRAMES[(FRAMES["filter"]=="z") & (FRAMES.badflag==0)]
assert len(FRAMES)==17
LIST = ROOT/"z_selection.csv"


def select():
    output,refs = [],[]
    for row in FRAMES.itertuples():
        d,r = measure(row,masked=True)
        output.append({key:d[key] for key in ("mjd","sha256","night","nref","scatter","bright",
                                             "mask","bright_mask","Ae","An","Ce","Cn","failed")})
        refs.extend(r)
    data = pd.DataFrame(output)
    data.to_csv(LIST,index=False)
    pd.DataFrame(refs).to_csv(ROOT/"z_references.csv",index=False)
    print(data.failed.value_counts().to_dict(),hashlib.sha256(LIST.read_bytes()).hexdigest())


def score():
    data = pd.read_csv(LIST,keep_default_na=False)
    assert len(data)==len(FRAMES) and data.sha256.nunique()==len(data)
    selected = set(data.sha256[data.failed==""])
    rows = []
    for row in FRAMES.itertuples():
        im,w,mjd,key = read(row)
        if key not in selected:
            continue
        pos = project(w,mjd)
        bright = center(im,pos[A],MASKS[0])[0]
        for angle in range(0,360,15):
            c,s = np.cos(np.deg2rad(angle)),np.sin(np.deg2rad(angle))
            test = pos[A]+np.array([[c,-s],[s,c]])@(pos[B]-pos[A])
            q,sn,width = center(im,test)
            offset = np.linalg.norm(vector(w,test,q))
            d = vector(w,bright,q)
            rows.append(dict(mjd=mjd,night=int(mjd),angle=angle,offset=offset,sn=sn,
                             width=width,passed=bool(sn>8 and offset<.5),
                             rho=np.linalg.norm(d),pa=np.degrees(np.arctan2(*d))%360))
    assert len(rows)==24*len(selected)
    if not rows:
        print("No usable z images")
        return
    result = pd.DataFrame(rows)
    result.to_csv(ROOT/"z_scores.csv",index=False)
    sources = result[result.passed]
    good = sources[sources.angle==0]
    nights = good.groupby("night")[["mjd","rho","pa"]].median()
    nights.to_csv(ROOT/"z_nights.csv")
    others = sources[sources.angle!=0]
    print("selected / passed",len(selected),len(good),"comparison hits",len(others))
    print("comparison nights",others.groupby("angle").night.nunique().to_dict())
    print(nights.round(5))
    print(nights.agg(["median","std"]).round(5))
    print("check residual, mask, scatter",data[data.failed==""]
          [["bright","mask","scatter"]].astype(float).agg(["median","max"]).round(4))


if __name__=="__main__":
    {"select":select,"score":score}[sys.argv[1]]()
