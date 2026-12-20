"""Refit all three data sets with an independent, freely phased inner Kepler orbit."""
from model import (HERE, SEASON, FORMAL, WIDE, FROZEN, Fit, Observations, RAD, TAU,
                   coefs, columns, np, pd, least_squares, ref, replace)


def kepler(lam, h, k):
    """K-normalized Kepler velocity from mean longitude and (e cos w, e sin w)."""
    # F = E+w, F - h sin F + k cos F = mean longitude
    F = lam.copy()
    for _ in range(5):
        F -= (F - h*np.sin(F) + k*np.cos(F) - lam)/(1.-h*np.cos(F)-k*np.sin(F))
    c, s = np.cos(F), np.sin(F)
    beta = 1./(1.+np.sqrt(1.-h*h-k*k))
    return h + (c - h + beta*k*(h*s - k*c))/(1.-h*c-k*s)


def qa():
    # Independent scalar parameterization through the true anomaly.
    m = np.linspace(-2*TAU, 2*TAU, 250)
    for e in (0., .008, .3):
        for w in (-2.5, -.7, .1, 1., 3.):
            E = m.copy()
            for _ in range(12):
                E = m + e*np.sin(E)
            f = np.arctan2(np.sqrt(1.-e**2)*np.sin(E), np.cos(E)-e)
            expected = np.cos(f+w) + e*np.cos(w)
            actual = kepler(m+w, e*np.cos(w), e*np.sin(w))
            np.testing.assert_allclose(expected, actual, atol=4.e-7)


def free_fit(o, kind, start, vary_period=False):
    """All residuals enter the same least squares call. No QR gradient used."""
    p = start["setting"]
    b = coefs(start)
    n = len(b)
    first = np.r_[b, start["K"], start["gamma"], 0., 0., .001, .001]
    if vary_period:
        first = np.r_[first, p]
    lo = np.r_[np.full(n, -np.inf), 10., -150., -.5, -.5, -.3, -.3]
    hi = np.r_[np.full(n, np.inf), 120., 150., .5, .5, .3, .3]
    if vary_period:
        lo, hi = np.r_[lo, .75*p], np.r_[hi, 1.25*p]

    def residual(x, detail=False):
        period = x[-1] if vary_period else p
        beta = x[:n]
        K, gamma, offset, tilt, h, k = x[n:n+6]
        T = columns(o.n, kind, period)[0]
        A = columns(o.an, kind, period)[0]
        V, D = columns(o.vn, kind, period)
        time = o.W@(T@beta-o.oc)
        gain, depth, _, resid = o.photometry(A@beta)
        lam = o.angle + np.pi/2. - RAD*(V@beta) + offset + tilt*(ref(o.vn)-1000.)/1000.
        rv = (gamma+K*kepler(lam,h,k)+D@beta-o.vel)/o.ve
        if detail:
            assert np.max(abs(A@beta)) + o.trial.width < .88*1440.
            cost = time@time + rv@rv - gain
            return dict(test=o.trial.tag, model=kind, start_period=p, varied=vary_period,
                        period=period, loss=cost, timing=time@time, gain=gain, rv=rv@rv,
                        locked=start["loss"], K=K, gamma=gamma, e=np.hypot(h,k),
                        offset=offset, tilt=tilt, ecosw=h, esinw=k,
                        **{f"b{i}": c for i,c in enumerate(beta)})
        return np.r_[time, resid*np.sqrt(o.aw), rv]

    fit = least_squares(residual, first, bounds=(lo, hi), x_scale="jac", max_nfev=300,
                        ftol=2.e-11, xtol=2.e-11, gtol=2.e-11)
    assert fit.success and np.all(fit.x>lo+1.e-6) and np.all(fit.x<hi-1.e-6), (o.trial,kind,fit.x)
    result = residual(fit.x, True)
    assert result["loss"] <= start["loss"] + 1.e-5
    np.testing.assert_allclose(result["loss"], fit.fun@fit.fun-o.aw@(o.centered**2), atol=1.e-6)
    return result


def main():
    qa()
    fits = pd.concat([pd.read_csv(HERE/x) for x in ("main.csv", "checks.csv")])
    rows=[]
    for trial in (SEASON, FORMAL, WIDE, replace(SEASON, tag="strict", strict=True),
                  replace(SEASON, tag="qlp", source="qlp"), replace(SEASON, tag="extra_rv", jitter=2.)):
        o = Observations(trial)
        best = fits[fits.test==trial.tag].set_index("model")
        for kind in ("linked", "intrinsic", "jump"):
            if kind != "jump":
                start = Fit(o, kind, FROZEN).solve(starts=(-2., 0., 2.))
                rows.append(free_fit(o,kind,start))
            rows.append(free_fit(o,kind,best.loc[kind],kind!="jump"))
    out = pd.DataFrame(rows)
    print(out[["test","model","period","loss","rv","e"]].round(3).to_string(index=False))
    out.to_csv(HERE/"kepler.csv", index=False, float_format="%.12g")


if __name__ == "__main__":
    main()
