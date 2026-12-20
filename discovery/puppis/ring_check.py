"""Exploratory image nulls at fixed angles. Run after measure.py."""
import numpy as np
import pandas as pd
from measure import ROOT, A, B, read, project, center, vector


def main():
    selected = pd.read_csv(ROOT/"measurements.csv",keep_default_na=False)
    keys = set(selected.sha256[selected.failed==""])
    frames = pd.read_csv(ROOT/"warp.txt",sep=r"\s+")
    rows = []
    for row in frames[frames["filter"]=="y"].itertuples():
        im,w,mjd,key = read(row)
        if key not in keys:
            continue
        pos = project(w,mjd)
        for rot in range(0,360,15):
            a = np.deg2rad(rot)
            c,s = np.cos(a),np.sin(a)
            test = pos[A] + np.array([[c,-s],[s,c]])@(pos[B]-pos[A])
            p,sn,width = center(im,test)
            offset = np.linalg.norm(vector(w,test,p))
            rows.append(dict(mjd=mjd,night=int(mjd),angle=rot,sn=sn,width=width,
                        offset=offset,passed=bool(sn>8 and offset<.5)))
    result = pd.DataFrame(rows)
    assert len(result)==24*len(keys)
    print("pass counts at each angle",result.groupby("angle").passed.sum().to_dict())
    print("nights with two detections",
          (result.groupby(["angle","night"]).passed.sum()==2).groupby(level=0).sum().to_dict())
    print("target offset max",result[result.angle==0].offset.max())
    result.to_csv(ROOT/"ring_checks.csv",index=False)


if __name__ == "__main__":
    main()
