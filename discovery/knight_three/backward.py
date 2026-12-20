"""Check whether keeping lone cells alive is necessary for entry."""
from base64 import b64encode
import verify as v

def main():
    src=frozenset({(0,0),(0,2),(1,3)})
    on={41,97,99,108,115,119,123,124,171,187}
    assert on<=v.FREE and 16 not in on
    rule=[int(a or k in on) for a,k in zip(v.BASE,v.CLASS)]
    assert not rule[16] and v.trajectory(v.J,rule,8)[0]==v.ORBIT
    s,used=v.trajectory(src,rule,32)
    assert next(i for i,q in enumerate(s) if v.norm(q) in v.PHASES)==16
    assert v.norm(s[16])==v.norm(s[24])==v.norm(s[32])
    assert s[16]!=s[24]
    print("first J shape",next(i for i,q in enumerate(s) if q and v.shape(q)==v.shape(v.J)))
    raw=b64encode(int("".join(map(str,rule)),2).to_bytes(64,"big")).decode().rstrip("=")
    out=v.ROOT/"no-survival.rle"
    out.write_text("x = 2, y = 4, rule = MAP"+raw+"\no2$o$bo!\n",encoding="ascii")
    assert v.read("no-survival")== (src,rule)
    # Start from the six-tick path's final J phase. Work backwards over
    # the specified history, imposing every live and dead output constraint.
    a,r=v.read("tick6")
    seq,_=v.trajectory(a,r,6)
    assert v.norm(seq[6]) in v.PHASES
    fixed={k:v.BASE[k] for k in v.FIXED}
    for prev,after in reversed(list(zip(seq,seq[1:]))):
        seen=set()
        for k,pts in v.blocks(prev).items():
            for p in pts:
                bit=int(p in after)
                assert fixed.setdefault(k,bit)==bit
                if bit:
                    seen.add(p)
        assert seen==after
    assert set(fixed)-v.FIXED==v.SOLUTIONS[6]|{41,69,87}
    assert all(fixed[k]==1 for k in v.SOLUTIONS[6])
    print("reverse constraints",len(fixed),"free",102-len(fixed))

if __name__=="__main__":
    main()
