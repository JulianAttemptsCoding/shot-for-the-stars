"""Profile a broad grid before local refinement. One local process, offline."""
from model import (SEASON, FORMAL, WIDE, FROZEN, HERE, Fit, Observations, replace, np, pd)
from scipy.optimize import minimize_scalar

PRIMARY = (SEASON, FORMAL, WIDE)
CHECKS = (replace(SEASON, tag="strict", strict=True),
          replace(SEASON, tag="extra_rv", jitter=2.),
          replace(SEASON, tag="qlp", source="qlp"),
          replace(SEASON, tag="no_gaia_phot", omit_gaia=True),
          replace(SEASON, tag="no_asas", no_asas=True),
          replace(SEASON, tag="grade_a", grade_a=True),
          replace(SEASON, tag="aperture_1", phot="MAG_1"),
          replace(SEASON, tag="no_rv", no_rv=True))
CYCLIC = ("linked", "intrinsic")
MODELS = (*CYCLIC, "linear", "quadratic", "jump", "ramp")


def grid(kind, dense):
    if kind in CYCLIC:
        return np.unique(np.r_[1./np.linspace(1./40000, 1./300, 398 if dense else 150),
                                FROZEN, np.arange(1700., 4900., 100. if dense else 200.)])
    if kind == "jump":
        return np.arange(-320., 601., 10. if dense else 20.)
    if kind == "ramp":
        return np.arange(-1900., 601., 25. if dense else 50.)
    return [0.]


def scan(o, kind, dense=True):
    rows = {}

    def objective(p, starts):
        try:
            fit = Fit(o, kind, p)
        except ValueError:
            return 1.e9
        row = fit.solve(starts)
        if row is not None and (p not in rows or row["loss"] < rows[p]["loss"]):
            rows[p] = row
        return rows[p]["loss"] if p in rows else 1.e9

    settings = grid(kind, dense)
    if len(settings) == 1:
        objective(0., np.arange(-12., 12.01, 1.))
    else:
        scores = np.array([objective(p, (0.,)) for p in settings])
        near = np.flatnonzero(scores < scores.min()+10.)
        # Repeat competitive minima from both sides in timing-error units.
        if dense:
            for i in near:
                scores[i] = objective(settings[i], (-2., 2.))
        troughs = [i for i in range(1, len(scores)-1) if scores[i] <= min(
            scores[i-1], scores[i+1], scores.min()+10.)]
        for i in sorted(troughs, key=lambda i: scores[i])[:6]:
            minimize_scalar(objective, args=((0., -2., 2.) if dense else (0.,),),
                            method="bounded", bounds=(settings[i-1], settings[i+1]),
                            options={"xatol": .02, "maxiter": 25})
    if not rows:
        return [], None
    best = min(rows.values(), key=lambda r:r["loss"])
    objective(best["setting"], np.arange(-7., 7.001, 1.))
    best = min(rows.values(), key=lambda r:r["loss"])
    Fit(o, kind, best["setting"]).verify(best)
    return list(rows.values()), best


def run(trials, dense):
    records, table = [], []
    for trial in trials:
        obs = Observations(trial)
        for kind in MODELS:
            rows, best = scan(obs, kind, dense)
            if best is None:
                print(trial.tag, kind, "no converged solution", flush=True)
                continue
            records.extend(rows)
            table.append(best)
            print(trial.tag, kind, *(round(best[k], 3) for k in (
                "setting", "loss", "timing", "gain", "rv", "oc1226")), flush=True)
    name = "main" if dense else "checks"
    fields = ["test", "model", "setting"]
    if dense:
        pd.DataFrame(records).sort_values(fields).to_csv(HERE/"profiles.csv", index=False, float_format="%.11g")
    pd.DataFrame(table).to_csv(HERE/f"{name}.csv", index=False, float_format="%.12g")


if __name__ == "__main__":
    run(PRIMARY, True)
    run(CHECKS, False)
