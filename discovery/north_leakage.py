"""Offline test of synchronous primary RV contamination at 05178+5402.

The primary alone sets the predicted curve. A fixed fraction of primary light
can induce a positive velocity slope. A non-detection cannot exclude scan- or
velocity-dependent contamination. This is not a dynamical mass estimate.
"""
from itertools import permutations, islice
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

HERE = Path(__file__).resolve().parent
DATA = HERE.parent / "doubles"
A, B = "266583779637681408", "266583779637681024"


def basis(t, phase, period, ecc):
    m = 2*np.pi*((t - 2000.)/period - phase)
    u = m.copy()
    for _ in range(8):
        u -= (u - ecc*np.sin(u) - m)/(1 - ecc*np.cos(u))
    assert np.max(np.abs(u - ecc*np.sin(u) - m)) < 1e-10
    q = 1 - ecc*np.cos(u)
    return np.column_stack((np.ones(len(t)), (np.cos(u)-ecc)/q+ecc,
                            np.sqrt(1-ecc**2)*np.sin(u)/q))


def fit(d, period, ecc):
    t, y, err = (d[k].to_numpy() for k in ("obs_time_rv", "radial_velocity", "radial_velocity_error"))
    def obj(phase, get=False):
        x = basis(t, phase, period, ecc)
        beta = np.linalg.lstsq(x/err[:, None], y/err, rcond=None)[0]
        return beta if get else np.sum(((y-x@beta)/err)**2)
    grid = np.arange(512)/512.
    p = grid[np.argmin([obj(i) for i in grid])]
    sol = minimize_scalar(obj, bounds=(p-1/512., p+1/512.), method="bounded",
                          options=dict(xatol=1e-11))
    assert sol.success
    beta = obj(sol.x, True)
    print("A", len(t), "gamma K phase chi2 dof", beta[0], np.linalg.norm(beta[1:]),
          sol.x, sol.fun, len(t)-4)
    return lambda times: basis(times, sol.x, period, ecc) @ beta


def slope(x, y, err):
    w = 1/err**2
    u = x-np.average(x, weights=w)
    return (u*w)@y/((u*w)@u)


def ranks(x):
    assert len(np.unique(x)) == len(x)
    return 2*x.argsort().argsort()-(len(x)-1)


def exact(x, y):
    # One-sided test for positive rank association under exchangeability.
    a, b = ranks(x), ranks(y)
    obs = a@b
    p = permutations(b)
    n = exceed = 0
    while chunk := list(islice(p, 32768)):
        exceed += np.count_nonzero(np.asarray(chunk)@a >= obs)
        n += len(chunk)
    return obs/(a@a), exceed/n


def check(d, k, perm=True):
    x,y,e = (d[c].to_numpy() for c in (k,"radial_velocity","radial_velocity_error"))
    loo = [slope(*(np.delete(z, i) for z in (x,y,e))) for i in range(len(x))]
    # A unit-slope model with free zero point vs a free constant.
    def chisq(z):
        return np.sum(((z-np.average(z, weights=e**-2))/e)**2)
    print(k,len(d),"slope, LOO range, chi2(0), chi2(1), rho, p+",
          np.round([slope(x,y,e),min(loo),max(loo),chisq(y),chisq(y-x),
                    *(exact(x,y) if perm else ())],5))


def main():
    rv = pd.read_csv(DATA/"epoch_rv.csv", dtype={"source_id":str,"transit_id":str})
    orb = pd.read_csv(DATA/"cache/orbits.csv",dtype={"source_id":str}).set_index("source_id").loc[A]
    d = rv[rv.rv_validity_flag].copy()
    d["strict"] = (d.radial_velocity_status.to_numpy(dtype="int64") >> 55 & 3)==0
    a,b = (d[d.source_id==key].sort_values("obs_time_rv").copy() for key in (A,B))
    assert (len(a),len(b),a.strict.sum(),b.strict.sum()) == (30,10,20,8)
    ta,tb = (z.obs_time_rv.to_numpy() for z in (a,b))
    for sub,name in [(a,"fit"), (a[a.strict],"strict_fit")]:
        b[name] = fit(sub,orb.period,orb.eccentricity)(tb)
    dt = abs(tb[:,None]-ta)*86400
    matched = dt.min(axis=1) <= 10
    b["seconds"] = dt.min(axis=1)
    b["direct"] = np.where(matched,a.radial_velocity.to_numpy()[dt.argmin(axis=1)],np.nan)
    b["direct_err"] = np.where(matched,a.radial_velocity_error.to_numpy()[dt.argmin(axis=1)],np.nan)
    assert matched.sum()==5 and np.sum(dt<=10)==5
    b.to_csv(HERE/"north_leakage.csv",index=False)
    for subset in (b,b[b.strict]):
        check(subset,"fit")
        check(subset,"strict_fit",False)
        # Exploratory robustness check. Group consecutive visits separated by
        # less than two days. Preserve the same groups when applying flags.
        g = (b.obs_time_rv.diff()>2).cumsum().loc[subset.index]
        cols = ["fit","radial_velocity","radial_velocity_error"]
        grouped = subset.groupby(g)[cols[:2]].mean()
        print("visit counts", g.value_counts(sort=False).tolist(),
              "group rho, p+", exact(*grouped.to_numpy().T),
              "omit-group slopes", np.round([slope(*subset.loc[g!=k,cols].to_numpy().T)
                                             for k in g.unique()],4))
        # Fit offsets per visit group, or a single offset and a common slope.
        w = subset.radial_velocity_error.to_numpy()**-1
        for offset in [pd.get_dummies(g,dtype=float).to_numpy(), np.ones((len(g),1))]:
            design = np.column_stack((offset,subset.fit))*w[:,None]
            coef,chi2,_,_ = np.linalg.lstsq(design,subset.radial_velocity*w,rcond=None)
            print("slope, chi2, dof",coef[-1],chi2,len(w)-len(coef))
    check(b[matched],"direct")
    z = ((b.direct-b.radial_velocity)/np.hypot(b.direct_err,b.radial_velocity_error)).dropna()
    print("simultaneous difference / formal sigma",z.round(2).tolist())
    print("secondary self-control, injected unit slope",slope(b.fit.to_numpy(),
          b.fit.to_numpy()+17,b.radial_velocity_error.to_numpy()))


if __name__ == "__main__":
    main()
