"""Offline consistency checks and conditional predictions. Run last."""
from model import (HERE, FILES, SEASON, FROZEN, Fit, Observations, np, pd, columns, coefs, ref)
from astropy.time import Time
from kepler import qa
from hashlib import sha256
from scipy.stats import binomtest


def forecast():
    fits = pd.concat([pd.read_csv(HERE/f"{name}.csv") for name in ("main","checks","stress")])
    usable = ("formal","season","wide","strict","extra_rv","qlp","grade_a","aperture_1",
              "sector12","sector30","qlp_sector12","qlp_sector30","gaia_pair")
    fits = fits[fits.test.isin(usable)&fits.model.isin(["linked","intrinsic","jump"])]
    # Nearly identical time of year for a three- or four-year velocity comparison.
    cycles = np.r_[1153, 1226, 1373, 1520, 1667, 1814]
    out=[]
    for r in fits.to_dict("records"):
        A, D = columns(cycles, r["model"], r["setting"])
        oc = A@coefs(r)
        v = D@coefs(r)
        for n, delay, vel in zip(cycles, oc, v):
            t = ref(n)+delay/1440
            out.append(dict(test=r["test"], model=r["model"], cycle=n,
                            date_tdb=Time(t+2457000, format="jd",scale="tdb").iso[:10],
                            btjd=t, offset_min=delay, outer_kms=vel,
                            delta_kms_from_1226=vel-v[1]))
    y = pd.DataFrame(out)
    y.to_csv(HERE/"forecast.csv", index=False, float_format="%.12g")
    print(y[y.test=="season"].round(3).to_string(index=False))
    for n in (1226,1667,1814):
        print(n,y[y.cycle==n].groupby("model").agg({"offset_min":["min","max"],
                       "delta_kms_from_1226":["min","max"]}).round(3))
    # Report how much the velocity forecast varies across alternative period
    # fits within a score tolerance, separately from the best-fit scenarios.
    a = pd.read_csv(HERE/"profiles.csv")
    b = a[a.model=="linked"].copy()
    for test, block in b.groupby("test"):
        kept = block[block.loss<=block.loss.min()+4.]
        sample = []
        for r in kept.to_dict("records"):
            v = columns(cycles, "linked",r["setting"])[1]@coefs(r)
            sample.append(v[-1]-v[1])
        print("profile within four score units", test, len(kept), min(sample), max(sample))


def simulation():
    d = pd.read_csv(HERE/"predict.csv")
    assert len(d)==12 and (d.simulations==16384).all()
    assert ((d.n_le_observed+d.n_ge_observed)==d.simulations).all()
    seq = []
    for row in d.itertuples():
        for direction, count in [("le",row.n_le_observed),("ge",row.n_ge_observed),
                                 ("ge_fixed",row.fixed_ge_obs)]:
            # Wilson bounds describe Monte Carlo counting uncertainty alone.
            bounds = binomtest(count,row.simulations).proportion_ci(method="wilson")
            seq.append(dict(test=row.test, model=row.model, direction=direction,
                            count=count, N=row.simulations, fraction=count/row.simulations,
                            low=bounds.low, high=bounds.high))
    out = pd.DataFrame(seq)
    out.to_csv(HERE/"simulation_intervals.csv", index=False, float_format="%.12g")
    print(out[(out.test=="season") & (out.direction!="ge_fixed")].round(5))


def main():
    qa()
    o = Observations(SEASON)
    assert (len(o.oc),len(o.an),len(o.nights),len(o.vel))==(65,783,625,27)
    d = pd.read_csv(HERE/"main.csv")
    for r in d[d.test=="season"].to_dict("records"):
        fit = Fit(o, r["model"], r["setting"])
        fit.verify(r)
        x = np.arange(len(fit.base))*.08+.12
        eps = 1.e-5
        approx = [(fit.cost(x+e)[0]-fit.cost(x-e)[0])/(2*eps) for e in np.eye(len(x))*eps]
        np.testing.assert_allclose(fit.cost(x)[1], approx, atol=1.e-5)
    for p in (300., FROZEN, 3385., 40000.):
        dt = .001
        from model import P, C
        plus = columns(o.vn+dt/P,"linked",p)[0]
        minus = columns(o.vn-dt/P,"linked",p)[0]
        v = columns(o.vn,"linked",p)[1]
        np.testing.assert_allclose(v[:,2:], (plus-minus)[:,2:]*C/(2*dt*1440.), atol=2.e-8)
    a = pd.read_csv(HERE/"checks.csv")
    b = a[a.test=="no_rv"].set_index("model")
    np.testing.assert_allclose(b.loc["intrinsic","loss"], b.loc["linked","loss"], atol=1.e-6)
    k = pd.read_csv(HERE/"kepler.csv")
    assert len(k)==30 and (k.loss<=k.locked+1.e-5).all()
    simulation()
    forecast()
    manifest = "".join(sha256(p.read_bytes()).hexdigest()+"  "+
                       p.relative_to(HERE.parents[2]).as_posix()+"\n" for p in FILES)
    (HERE/"inputs.sha256").write_bytes(manifest.encode("utf8"))
    print("PASS direct costs, score gradients, RV derivative, Kepler calculation, null test, forecasts")


if __name__ == "__main__":
    main()
