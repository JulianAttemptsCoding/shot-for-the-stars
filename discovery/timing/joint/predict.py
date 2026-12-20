"""Conditional check using velocities held out of fitting the eclipse coefficients.

The statistic includes a fresh period search in each draw. The period grid is
finite. Conditioning on measured eclipse data is deliberate, not a full
simulation of the clock data or a model evidence calculation.
"""
from model import SEASON, FROZEN, Observations, Fit, coefs, columns, RAD, HERE, np, pd, replace
from scan import scan

NSIM = 16384
RNG = 454543162


def trains(base):
    # Neither the clock estimates nor this frequency grid can see the RVs.
    train = Observations(replace(base, no_rv=True))
    rows, _ = scan(train, "intrinsic", True)
    tab = pd.DataFrame(rows).sort_values("setting")
    assert np.all(tab.rv==0.) and (tab.setting==FROZEN).any()
    return tab


def predictions(o, tab):
    phases, derivs = [], []
    for row in tab.to_dict("records"):
        b = coefs(row)
        A, D = columns(o.vn, "linked", row["setting"])
        phases.append(-np.sin(o.angle - RAD*(A@b)))
        derivs.append(D@b)
    return np.array(phases), np.array(derivs)


def evaluate(o, tab, seed):
    x, dv = predictions(o, tab)
    w = o.vw
    w = w/w.sum()
    # Center each candidate and project out the inner semi-amplitude
    # separately at each period. A free gamma is completely unconstrained.
    xc = (x - (x@w)[:, None])/o.ve
    dc = (dv - (dv@w)[:, None])/o.ve
    xx = np.einsum("ij,ij->i",xc,xc)
    xd = np.einsum("ij,ij->i",xc,dc)
    dd = np.einsum("ij,ij->i",dc,dc)
    i = int(np.argmin(tab.loss.to_numpy()))
    j = int(np.flatnonzero(tab.setting.to_numpy()==FROZEN)[0])

    def profile(vel, verify=False):
        yc = (vel - (vel@w)[:,None])/o.ve
        yy = np.einsum("ij,ij->i", yc, yc)
        xy = yc@xc.T
        dy = yc@dc.T
        intrinsic = yy[:,None] - xy**2/xx
        physical = yy[:,None] + dd - 2*dy - (xy-xd)**2/xx
        if verify:
            for k in (i, j, 0, len(tab)-1):
                for add, costs in ((0., intrinsic),(dv[k], physical)):
                    a = np.column_stack((np.ones_like(x[k]), x[k]))/o.ve[:,None]
                    y = (vel[0]-add)/o.ve
                    fit = np.linalg.lstsq(a,y,rcond=None)[0]
                    np.testing.assert_allclose(costs[0,k], np.linalg.norm(a@fit-y)**2, atol=1.e-8)
        a = intrinsic + tab.loss.to_numpy()
        b = physical + tab.loss.to_numpy()
        return (b.min(axis=1)-a.min(axis=1), physical[:,j]-intrinsic[:,j],
                b.argmin(axis=1))

    actual, fixed, pick = profile(o.vel[None,:], True)
    k = int(pick[0])
    print(o.trial.tag, "timing", tab.setting.iloc[i], "observed delta", actual[0],
          "linked counterfit", tab.setting.iloc[k], "fixed", fixed[0],flush=True)
    results = []
    rng = np.random.default_rng(seed)
    # A positive statistic disfavors the physically linked velocity.
    # The 41 km/s value sets a common inner scale, refitted in every draw.
    models = (("no_outer",x[i]*41.), ("frozen_period",x[j]*41.+dv[j]),
              ("linked_example",x[k]*41.+dv[k]))
    for label, mean in models:
        samples = []
        for _ in range(NSIM//256):
            velocity = mean + o.ve*rng.standard_normal((256,len(mean)))
            samples.append(profile(velocity))
        sim, same, winners = (np.concatenate(part) for part in zip(*samples))
        q05,q50,q95 = np.quantile(sim, [.05,.5,.95])
        results.append(dict(test=o.trial.tag, model=label, N=len(o.vel), simulations=len(sim),
                            grid=len(tab), timing_days=tab.setting.iloc[i],
                            linked_days=tab.setting.iloc[k], delta=actual[0], fixed_delta=fixed[0],
                            q05=q05, q50=q50, q95=q95, n_le_observed=(sim<=actual[0]).sum(),
                            n_ge_observed=(sim>=actual[0]).sum(), fixed_ge_obs=(same>=fixed[0]).sum(),
                            winner_p05=np.quantile(tab.setting.to_numpy()[winners], .05),
                            winner_p95=np.quantile(tab.setting.to_numpy()[winners], .95)))
    return results


if __name__ == "__main__":
    tab = trains(SEASON)
    results = []
    for index, trial in enumerate((SEASON, replace(SEASON, tag="strict", strict=True),
                                   replace(SEASON, tag="extra_rv", jitter=2.),
                                   replace(SEASON, tag="qlp", source="qlp"))):
        if trial.source=="qlp":
            tab = trains(trial)
        results.extend(evaluate(Observations(trial), tab, RNG+index))
    out = pd.DataFrame(results)
    print(out[["test","model","delta","q05","q50","q95","n_le_observed","fixed_ge_obs"]].round(3))
    out.to_csv(HERE/"predict.csv",index=False,float_format="%.12g")
