"""Circuit certificate, long streams, counterexample and replayable files."""
from itertools import groupby
from pathlib import Path
import sys
from network import ROOT, step, proof, geometry, WORDS, label, truth, run, rle

def encode(s,name,note):
    lines=rle(s,name,note).splitlines()
    seq=''.join(lines[3:])
    text=''
    for symbol,items in groupby(seq):
        n=len(list(items))
        text+=(str(n) if n>1 else '')+symbol
    return '\n'.join(lines[:3]+[text[i:i+68] for i in range(0,len(text),68)])+'\n'

def save(name,data):
    path=ROOT/(name+'.rle')
    if '--emit' in sys.argv:
        path.write_text(data,encoding='ascii')
    assert path.read_text(encoding='ascii')==data

def advance(s,n):
    for _ in range(n):
        s=step(s)
    return s

def main():
    k=15
    spacing=192
    d,base,lanes,ready,out=geometry(k)
    assert proof(k,spacing,True)
    print('PASS all phases of the geometric certificate, delay',d,'ticks, spacing',spacing)
    # Exercise independent inputs supplied on both rails. Copies are external.
    xor=[(a,1-b,1-a,b) for a in (0,1) for b in (0,1)]
    assert [truth(w) for w in xor]==[0,1,1,0]
    for w in WORDS:
        start,end=run(k,spacing,[w])
        save('in-'+label(w),encode(start,'Three NAND gates, data '+label(w),
             'Input at tick 0. Read at tick 195. AB OR CD = '+str(truth(w))+'.'))
        assert end==base.union(out(62+d) if truth(w) else ())
        assert advance(ready(w,-100),100)==ready(w,0)
    # Compact alternative passes the single-slot check but fails on longer approach.
    d0,q0,l0,start0,out0=geometry(11)
    w=(1,1,0,0)
    run(11,192,[w])
    assert advance(start0(w,-100),100+d0+62)!=q0|out0(d0+62)
    assert not proof(11,192)
    print('PASS 16 single slots, long approaches and failing compact-layout control')
    for name,words in [('xor',xor),('all',WORDS)]:
        s,end=run(k,spacing,words)
        bits=''.join(str(truth(w)) for w in words)
        save(name,encode(s,'Three NAND gates, '+name,
             'Read at ticks 195 + 192n. Outputs '+bits+'.'))
        print('PASS',name,bits,'end tick',195+(len(words)-1)*spacing,
              'start/end populations',len(s),len(end))

if __name__=='__main__':
    main()
