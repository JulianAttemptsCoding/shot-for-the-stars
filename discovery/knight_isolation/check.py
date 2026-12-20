"""Second check. Dense windows, absolute coordinates and one decision per branch."""
import base64, sys
from pathlib import Path
from math import comb
from functools import lru_cache
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'knight_three'))
import verify as v

ROOT = Path(__file__).resolve().parent
START=frozenset(((0,0),(0,2),(1,3)))
WITNESSES={
    "fast10":{41,97,99,108,115,119,123,124,171,187},
    "fast12":{41,61,85,94,109,113,115,119,124,171,229,254},
    "minimum9":{41,78,99,115,119,124,171,255,511},
    "trail82":{41,61,113,115,119,124,171,187,325},
    "loop308":{41,61,68,115,119,124,171,325,367},
}
JFREE=v.FREE-{16}
assert len(JFREE)==43 and 16 in v.FREE and not v.BASE[16]
assert (ROOT/'julian.rle').read_bytes()==(v.ROOT/'julian.rle').read_bytes()

def write_rule(name,on):
    assert on <= JFREE
    data=''.join('1' if v.BASE[i] or v.CLASS[i] in on else '0' for i in range(512))
    key=base64.b64encode(int(data,2).to_bytes(64,'big')).decode().rstrip('=')
    return f"#N {name}\nx = 2, y = 4, rule = MAP{key}\no2$o$bo!\n"

def witness(name,on):
    path=ROOT/(name+'.rle')
    if '--emit' in sys.argv:
        path.write_text(write_rule(name,on),encoding='ascii')
    assert path.read_text(encoding='ascii')==write_rule(name,on)
    raw=path.read_text().split('MAP')[1].split()[0]
    rule=[int(b) for c in base64.b64decode(raw+'==') for b in format(c,'08b')]
    assert {v.CLASS[i] for i in range(512) if rule[i]!=v.BASE[i]}==on
    assert not rule[16] and v.trajectory(v.J,rule,8)[0]==v.ORBIT
    t={'fast10':16,'fast12':16,'minimum9':33,'loop308':310,'trail82':124}[name]
    if name=='loop308':
        states,read=v.trajectory(START,rule,310)
        assert states[310]==states[2] and len({v.norm(s) for s in states[:310]})==310
        assert not {v.norm(s) for s in states}&v.PHASES
    elif name=='trail82':
        states,read=v.trajectory(START,rule,124)
        shift=lambda s:v.translate(s,-7,7)
        tile=states[124]-shift(states[42])
        assert len(tile)==12 and len(states[42])==14
        assert states[124]==tile|shift(states[42])
        both,used=v.trajectory(tile,rule,1)
        read |= used
        assert both[-1]==tile
        # No radius-one window can see this tile and its shifted successor
        # or any part of the following 82 phases of the advancing front.
        halo={(x+i,y+j) for x,y in tile for i in range(-2,3) for j in range(-2,3)}
        assert not halo&shift(tile)
        for s in states[42:124]:
            assert not shift(s)&halo
            assert max(x for x,y in shift(shift(s)))<min(x for x,y in halo)
        assert max(x for x,y in shift(shift(tile)))<min(x for x,y in halo)
        assert not {v.norm(s) for s in states}&v.PHASES
        assert min(map(len,states[42:124]))+12>14
        # Early contacts actually share a neighborhood. Check directly before induction.
        assert all(states[i+82]==tile|shift(states[i]) for i in range(4,42))
    else:
        states,read=v.trajectory(START,rule,t+16)
        assert next(i for i,s in enumerate(states) if v.norm(s) in v.PHASES)==t
        assert v.norm(states[t])==v.norm(states[t+8])==v.norm(states[t+16])
        print(name,'J silhouette',next(i for i,s in enumerate(states) if v.shape(s)==v.shape(v.J)))
    assert on<=read
    print(name,'rule classes still free under S0 off',len(JFREE-read))

@lru_cache(None)
def wt(n,k):
    return sum(comb(n,i) for i in range(min(n,k)+1))

def independent(seed,cap,limit=None):
    # No puffer shortcut here. All paths up to the matching upper bounds
    # are tested. For cap 8 and for every other seed there is no time bound.
    hits=[]
    def visit(s,t,seen,on,off):
        key=v.norm(s)
        remaining=cap-len(on)
        unresolved=JFREE-on-off
        if key in v.PHASES:
            hits.append((t,on,off))
        elif t!=limit and len(s)>=3 and key not in seen and len({v.norm(x) for x in v.images(s)})==8:
            assert len(s)<512 and t<500
            groups=v.blocks(s)
            asked=groups.keys()&unresolved
            if asked and remaining:
                k=max(asked)
                return visit(s,t,seen,on,off|{k})+visit(s,t,seen,on|{k},off)
            nxt=frozenset(p for k,g in groups.items() if v.BASE[k] or k in on for p in g)
            return visit(nxt,t+1,seen|{key},on,off|asked)
        return wt(len(unresolved),remaining)
    assert visit(seed,0,set(),set(),set())==wt(43,cap)
    return hits

def full():
    ss=v.box(3,4)
    assert len(ss)==88
    for s in ss:
        if frozenset(s)!=START:
            assert not independent(frozenset(s),43)
    assert not independent(START,8)
    nine=independent(START,9,33)
    assert len(nine)==1 and nine[0][:2]==(33,WITNESSES['minimum9'])
    hits=independent(START,43,16)
    assert sorted(t for t,on,off in hits)==[16,16]
    for name in ('fast10','fast12'):
        t,on,off=next(h for h in hits if h[1]==WITNESSES[name])
        states,used=v.trajectory(START,[v.BASE[k] or v.CLASS[k] in on for k in range(512)],16)
        assert used&JFREE==on|off and len(on|off)==19
    print('Dense independent check of optimality and fastest families passed')

if __name__=='__main__':
    for name,on in WITNESSES.items():
        witness(name,on)
    if '--full' in sys.argv:
        full()
    print('PASS')
