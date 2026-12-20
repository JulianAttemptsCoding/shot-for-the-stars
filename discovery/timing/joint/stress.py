"""Test possible sector systematics, Gaia timing dates and primary leverage."""
from model import SEASON, HERE, pd, np, Observations, replace, data, P, EPOCH, ref
from scan import scan

EXTRA = (replace(SEASON, tag="sector12", sector_floor=.2),
         replace(SEASON, tag="sector30", sector_floor=.5),
         replace(SEASON, tag="qlp_sector12", source="qlp", sector_floor=.2),
         replace(SEASON, tag="qlp_sector30", source="qlp", sector_floor=.5),
         replace(SEASON, tag="gaia_pair", near_pair=True),
         replace(SEASON, tag="omit_11_12", omit_season=11),
         replace(SEASON, tag="omit_37_38", omit_season=37),
         replace(SEASON, tag="omit_64_65", omit_season=64))


def shifts():
    t = data()[0].copy()
    t["oc"] = 1440*(t.t-ref(t.cycle))
    q = t[t.source=="qlp"].set_index("cycle")
    c = t[t.source=="cut"].set_index("cycle")
    dif = q.oc-c.oc
    results = []
    for sector in (11,12,37,38,64,65):
        rows = dif.loc[q[q.sector==sector].index].dropna()
        results.append(dict(sector=sector, common=len(rows), mean=rows.mean(),
                            median=rows.median(), std=rows.std()))
    out = pd.DataFrame(results)
    out.to_csv(HERE/"reductions.csv", index=False)
    print(out.round(3).to_string(index=False), flush=True)


if __name__ == "__main__":
    shifts()
    results = []
    for trial in EXTRA:
        obs = Observations(trial)
        for k in ("linked", "intrinsic", "jump", "quadratic", "linear"):
            _, row = scan(obs, k, False)
            if row is not None:
                results.append(row)
        if results:
            group = pd.DataFrame(results)
            g = group[group.test==trial.tag]
            print(trial.tag, g[["model","setting","loss","oc1226"]].round(2).to_string(index=False), flush=True)
    pd.DataFrame(results).to_csv(HERE/"stress.csv", index=False, float_format="%.12g")
