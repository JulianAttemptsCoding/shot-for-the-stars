"""A single-rail full adder, three independent data pulses and six clock pulses."""
from cascade import setup
from half import *

delay,lines,exits,first,raw=setup(23,0)
assert delay==183
SUM=exits[1]
def F(t):return frozenset((193-y,x-93) for x,y in A(t+2))
def G(t):return frozenset((x+12,87-y) for x,y in A(t+2))
def load(w,t):return first(w,t)|F(t)|G(t)
def goal(w,t):
    return (G(t) if sum(w)>=2 else frozenset())|(SUM(t) if sum(w)%2 else frozenset())
def main():
    assert clock_proof((*lines,F,G),(SUM,G),3,load,goal,468,480)
    words=list(product((0,1),repeat=3))
    for w in words:
        write_and_test('full-'+''.join(map(str,w)),[w],load,goal,480,468)
    write_and_test('full-stream',words,load,goal,480,468)
    for w in words:
        # A long start protects against collisions hiding before initial contact.
        assert evolve(load(w,-240),240)[-1]==load(w,0)
        s=load(w,0)
        for t in range(457):s=step(s)
        assert s==G(457)|(F(457) if sum(w)<2 else frozenset())|(SUM(457) if sum(w)%2 else frozenset())
    print('PASS sum and carry on single lanes, slot 480, full truth table')
if __name__=='__main__':main()
