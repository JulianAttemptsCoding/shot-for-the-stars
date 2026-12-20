"""Independent finite proof for every finite bit stream, with positive and negative controls."""
from itertools import product
from check import tick, trace, move, parse, shape, reflect

def translate(seq,t,d):
    k,r = divmod(t,len(seq))
    return move(seq[r],d[0]*k,d[1]*k)

Q = {(x,y) for x in [15,16] for y in [-2,-1,11,12]}
J = trace(parse('julian'),7)
C = trace(parse('axial'),4)
A = lambda t: translate(J,t,(2,1))
B = lambda t: reflect(A(t))
R = lambda t: {(y+17,x-10) for x,y in A(t+3)}
F = lambda t: move(translate(C,t-13,(2,0)),3,2)
ZERO = (0,0)
CLOCK = 80
BITS = ('00','01','10','11')
WORDS = ('11','10','01','00','11')

def inputs(bits,t,nand):
    return (A(t) if bits[0]=='1' else set()) | (B(t) if bits[1]=='1' else set()) | (R(t) if nand else set())

def truth(bits,nand):
    return (bits=='11') ^ nand

def output(bits,t,nand):
    return (R(t) if nand else F(t)) if truth(bits,nand) else set()

def clear(s,ds,v,dv):
    """Prove s+k ds and v+l dv stay outside each other's 3x3 windows for k,l>=0."""
    for x,y in product(range(-1,2),repeat=2):
        if x*ds[0]+y*ds[1]>0 or x*dv[0]+y*dv[1]<0: continue
        if min(x*a+y*b for a,b in v)-max(x*a+y*b for a,b in s)>2*(abs(x)+abs(y)):
            return True
    return False

def groupcheck(nand):
    f = R if nand else F
    channels = [(A,(-20,-10)),(B,(-20,10))]
    if nand: channels.append((R,(-10,-20)))
    channels.append((f,(10,20) if nand else (32,0)))
    single = {w:trace(Q|inputs(w,0,nand),CLOCK) for w in BITS}
    for w,states in single.items():
        for t in range(62,CLOCK+1):
            assert states[t] == Q|output(w,t,nand)
        assert shape(parse(('nand' if nand else 'and')+'-'+w))==shape(Q|inputs(w,-16,nand))
    assert trace(Q|A(0),56)[56] == trace(Q|B(0),56)[56] == Q
    assert trace(Q|A(0)|B(0),13)[13] == Q|F(13)
    assert trace(Q|A(0)|B(0)|R(0),62)[62] == Q
    if nand:
        for w in BITS:
            andonly = trace(Q | inputs(w,0,False),CLOCK)
            differ = [t for t in range(CLOCK+1) if single[w][t] != andonly[t]|R(t)]
            assert differ == (list(range(52,CLOCK+1)) if w=='11' else [])
    # Future inputs can have negative indices and past outputs can be arbitrarily old.
    # Treat all possible lanes as present, including those that are zero in some words.
    for t in range(CLOCK):
        streams=[]
        for lane,d in channels:
            t0 = t+(-CLOCK if d[0]<0 else CLOCK)
            start = lane(t0)
            assert move(start,*d) == lane(2*t0-t)
            assert tick(start)==lane(t0+1)
            assert clear(start,ZERO,move(start,*d),d)
            for v,dv in streams: assert clear(start,d,v,dv)
            for w in BITS: assert clear(single[w][t],ZERO,start,d)
            streams.append((start,d))
    print('NAND' if nand else 'AND', 'single inputs 00,01,10,11 ->',
          ''.join(str(int(truth(w,nand))) for w in BITS),'all 80 separation phases passed')

def replay(nand):
    """Simulate an actual exported sequence, checking every intermediate state."""
    label = 'nand' if nand else 'and'
    s = Q.union(*(inputs(w,-16-j*CLOCK,nand) for j,w in enumerate(WORDS)))
    assert shape(parse(label+'-stream')) == shape(s)
    isolated = {w:trace(Q|inputs(w,0,nand),CLOCK) for w in BITS}
    for t in range(-16,len(WORDS)*CLOCK+1):
        k,r = divmod(t,CLOCK)
        target = set(Q) if not 0<=k<len(WORDS) else set(isolated[WORDS[k]][r])
        for j,w in enumerate(WORDS):
            if j<k: target.update(output(w,t-j*CLOCK,nand))
            if j>k: target.update(inputs(w,t-j*CLOCK,nand))
        assert s==target,(label,t)
        # Independent row-major update on the union of local bounding boxes.
        s = sparse_tick(s)
    print(label,'five-slot RLE, inputs',','.join(WORDS),'->',''.join(str(int(truth(w,nand))) for w in WORDS))

def sparse_tick(s):
    from check import BITS as table
    candidates={(x+i,y+j) for x,y in s for i in (-1,0,1) for j in (-1,0,1)}
    def live(x,y):
        k = 0
        for b in (y-1,y,y+1):
            for a in (x-1,x,x+1):
                k = 2*k + ((a,b) in s)
        return (table>>(511-k))&1
    return {p for p in candidates if live(*p)}

def main():
    if not __debug__: raise RuntimeError('Assertions required')
    assert tick(Q)==Q and tick(J[7])==A(8) and tick(C[4])==move(C[0],2,0)
    for nand in (False,True):
        groupcheck(nand)
        replay(nand)
    # Removing the absorbers leaves a false output on a lone data lane.
    assert trace(A(0),62)[62]==A(62) and A(62)
    # With the clock missing the 00 case of NAND fails.
    assert trace(Q,62)[62] != Q|R(62)
    print('Controls passed. PASS')

if __name__=='__main__':
    main()
