"""Compare stored 5S oblique phases to the eight phases in all orientations."""
import hashlib
from pathlib import Path
import re
import sys

def shape(code):
    x = y = 0
    cells = []
    for n, op in re.findall(r"(\d*)([bo$])", code):
        step = int(n or 1)
        if op == "$":
            y += step
            x = 0
        else:
            if op == "o":
                cells.extend((x+i, y) for i in range(step))
            x += step
    left = min(x for x, y in cells)
    top = min(y for x, y in cells)
    return tuple((x-left,y-top) for x,y in cells)

def check(path):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == "f136c3632e1bcba5b9cdad0177a1fa3c31ae1d9e651980ab5d3a3d095e91e7a9"
    phases = {shape(s) for s in Path(__file__).with_name("equivalents.txt").read_text().splitlines()}
    assert len(phases) == 64 and shape("2$3b4o$5bo$5bo$3bobo$4bo!") in phases
    assert shape("3bo2$o2bo!") == shape("4bo2$bo2bo!")
    hits = tested = 0
    with path.open(encoding="ascii") as stream:
        for row, line in enumerate(stream, 1):
            pop, rule, x, y, p, code = map(str.strip,line.split(",",5))
            if (x,y,p) == ("2","1","8"):
                print("same motion",row,line.strip())
                assert shape(code) == shape("4bo2$bo2bo!")
            if int(pop) in {9,10,11,14}:
                tested += 1
                if shape(code) in phases:
                    print("stored shape",row,line.strip())
                    hits += 1
    print(row,tested,hits)

if __name__ == "__main__":
    check(Path(sys.argv[1]))
