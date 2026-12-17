"""Retrieve all-source Gaia DR4 RV quality for the retained pairs."""
import csv
from pathlib import Path
import requests

ids = ["3033874742246494848", "3033874742246495744", "266583779637681408", "266583779637681024"]
cols = """source_id,grvs_mag,radial_velocity_single,radial_velocity_single_error,
radial_velocity_single_is_valid,rv_invalid_reason,radial_velocity_sys,
rv_nb_stat_transits,rv_nb_stat_transits_robust,rv_nb_deblended_transits,
rv_min_robust,rv_max_robust,rv_amplitude_robust,rv_interquartile_range_robust,
rv_mean_of_errors,rv_chisq_pvalue,fraction_double_lined""".replace("\n","")
query = f"SELECT {cols} FROM gaiadr4.all_source_rvs WHERE source_id IN ({','.join(ids)})"
r = requests.get("https://gea.esac.esa.int/tap-server/tap/sync", params=dict(
    REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=query),timeout=45)
r.raise_for_status()
rows = list(csv.DictReader(r.text.splitlines()))
assert sorted(i["source_id"] for i in rows)==sorted(ids)
for i in rows:
    if i["source_id"] == ids[1]:
        assert i["radial_velocity_single_is_valid"]=="false"
        continue
    assert i["radial_velocity_single_is_valid"]=="true"
    amp = float(i["rv_max_robust"])-float(i["rv_min_robust"])
    assert abs(amp-float(i["rv_amplitude_robust"]))<0.001
    assert float(i["rv_chisq_pvalue"])==0 and int(i["rv_nb_stat_transits_robust"])>=20
    print(i["source_id"],amp)
with Path("rvs_quality.csv").open("w", newline="") as f:
    writer=csv.DictWriter(f,fieldnames=cols.split(","))
    writer.writeheader()
    writer.writerows(sorted(rows,key=lambda i:ids.index(i["source_id"])))
