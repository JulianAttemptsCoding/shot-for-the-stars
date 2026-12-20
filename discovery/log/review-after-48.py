"""Cross-check the independent table against the launch code and original lanes."""
import csv
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Enable assertions")

ROOT = Path(__file__).resolve().parents[1]/"knight_adder"
sys.path.insert(0,str(ROOT))
import independent as grid
from arithmetic import assemble


def check(rows):
    assert len(rows)==469
    no_prefix = two_words = 0
    for d,row in enumerate(rows,469):
        assert int(row["gap"])==d
        digit,tick = int(row["digit"]),int(row["file_tick"])
        x,y = int(row["center_x"]),int(row["center_y"])
        assert 0<=digit<=6 and 469*digit-3*d<=199
        assert tick>=0
        no_prefix += tick-3*d<0
        two_words += tick-d<0
        for which,order,i in (("older",3,digit),("younger",4,0)):
            lane = row[which+"_lane"]
            time = tick-29-order*d
            assert time<=0 and time-i*grid.T==int(row[which+"_time"])
            pulse = grid.site(lane,time,i)
            assert any(abs(a-x)<=1 and abs(b-y)<=1 for a,b in pulse)
            operand = 1<<digit if order==3 and lane=="A" else 0
            assert pulse<=assemble(operand,0,digit+1,time)
    assert (no_prefix,two_words)==(469,161)


if __name__=="__main__":
    data = list(csv.DictReader((ROOT/"separation-witnesses.csv").read_text().splitlines()))
    check(data)
    for field,value in (("center_x","-111"),("file_tick","-862"),("digit","2")):
        changed = [dict(data[0],**{field:value})]+data[1:]
        try:
            check(changed)
        except AssertionError:
            continue
        raise AssertionError("Failed to catch altered "+field)
    print("PASS 469 centers and 938 pulse memberships. Rejected all three altered examples.")
