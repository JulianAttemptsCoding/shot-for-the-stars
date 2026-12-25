"""Read the prime-gap list (allgaps.sql) as plain text; nothing in it is executed."""
import re
PAT = re.compile(r"INSERT INTO gaps VALUES\((\d+),(\d),'(.)','(.)','(.)','([^']*)',(-?\d+),([\d.]+),(\d+),'([^']*)'\)")

def load(path):
    out = {}
    with open(path, encoding='utf-8', errors='replace') as fh:
        for line in fh:
            m = PAT.match(line)
            if m:
                g, _, cat, first, cert, who, year, merit, digits, start = m.groups()
                out[int(g)] = dict(merit=float(merit), who=who, year=int(year), digits=int(digits),
                                   start=start, kind=cat + first + cert)
    return out
