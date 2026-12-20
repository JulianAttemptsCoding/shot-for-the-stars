"""Reproduce and perturb the Puppis comparisons using only tracked CSVs."""
import csv
import itertools
import math
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


def catalog(path):
    with (ROOT / path).open(encoding="utf-8-sig") as stream:
        for row in csv.DictReader(stream):
            yield row.pop("source_id"), {k: float(v or "nan") for k, v in row.items()}


def compare():
    pair = dict(catalog("triples/astrometry.csv"))
    a = pair["3033874742246494848"]
    weighted = sum(s["parallax"]/s["parallax_error"]**2 for s in pair.values()) / sum(
        1/s["parallax_error"]**2 for s in pair.values())
    fields = []
    for sid, s in catalog("doubles/cache/field_3033874742246494848.csv"):
        if sid in pair:
            continue
        dx = math.radians(s["ra"] - a["ra"])
        dy = math.radians(s["dec"] - a["dec"])
        factor = math.cos(math.radians(a["dec"])) * math.cos(math.radians(s["dec"]))
        sep = 7200 * math.degrees(math.asin(math.sqrt(
            math.sin(dy/2)**2 + factor*math.sin(dx/2)**2)))
        pm = math.hypot(s["pmra"]-a["pmra"], s["pmdec"]-a["pmdec"])
        z = [abs(s["parallax"]-p)/math.hypot(s["parallax_error"], err)
             for p, err in [(a["parallax"], a["parallax_error"]), (weighted, .03)]]
        if all(map(math.isfinite, [pm, *z])):
            fields.append((sid, sep, s["phot_g_mean_mag"], pm, z))
    for annulus, mag, motion, model, sigma in itertools.product(
            [True, False], [18, 18.5], [1.3, 1.0], [0, 1], [4, 3]):
        sample = [r for r in fields if (not annulus or 33 < r[1] < 720) and r[2] < mag]
        matched = [sid for sid, _, _, pm, z in sample if pm < motion and z[model] < sigma]
        yield ("annulus" if annulus else "full", mag, motion, "weighted" if model else "primary",
               sigma, len(sample), len(matched), " ".join(matched))


if __name__ == "__main__":
    print("area,G_limit,pm_limit,parallax_model,sigma,usable,matches,ids")
    for values in compare():
        print(",".join(map(str, values)))
