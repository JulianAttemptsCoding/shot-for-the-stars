"""Check the two candidate cones and a multiple-star control at SIMBAD."""
import csv
import re
from pathlib import Path
import requests


def cone(coord, radius):
    r = requests.get("https://simbad.harvard.edu/simbad/sim-coo", params={
        "Coord": coord, "Radius": radius, "Radius.unit": "arcsec",
        "output.format": "ASCII"}, timeout=30)
    r.raise_for_status()
    body = r.text
    assert f"radius: {radius} arcsec" in body and f"coord {coord}" in body
    if body.startswith("!! No astronomical object found"):
        return []
    n = re.search(r"Number of objects : (\d+)", body)
    assert n and "#bib" in body
    rows = []
    for line in body.splitlines():
        fields = [v.strip() for v in line.split("|")]
        if fields[0].isdigit() and len(fields) >= 7:
            rows.append((float(fields[1]), fields[2], fields[3], int(fields[-2])))
    assert len(rows) == int(n[1])
    return rows


if __name__ == "__main__":
    fields = [("07351-1212","113.778125 -12.20946",60),
              ("05178+5402","79.4722917 +54.0337667",18),
              ("Castor","113.65 +31.8883",60)]
    result = []
    for label, coord, radius in fields:
        rows = cone(coord, radius)
        print(label,rows)
        if label == "Castor":
            assert sum("alf Gem" in name and bib > 0 for _,name,_,bib in rows) >= 2
        if label == "07351-1212":
            assert any(name == "TYC 5405-1190-1" and d < 0.1 for d,name,_,_ in rows)
        for row in rows or [("", "", "", "")]:
            result.append((label,coord,radius,len(rows),*row))
    with Path("simbad_cones.csv").open("w",newline="",encoding="utf8") as f:
        out = csv.writer(f)
        out.writerow("field,center_deg,radius_arcsec,count,dist_arcsec,identifier,type,bib".split(","))
        out.writerows(result)
