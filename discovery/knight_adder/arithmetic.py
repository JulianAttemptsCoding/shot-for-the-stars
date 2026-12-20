"""Compile a word pair into separated incoming Knights and decode the output."""
from itertools import groupby
from chain import *
from base64 import b64decode
import re
T,S=geom(82)
def assemble(x,y,n,t=-29):
    assert 0<=x<2**n and 0<=y<2**n and n>=1 and t<=0
    return frozenset().union(*(move(load(((x>>i)&1,(y>>i)&1,0),t-i*T),times(S,i)) for i in range(n)))

def outputs(t,n):
    return [move(SUM(t-i*T),times(S,i)) for i in range(n)]+[move(G(t-(n-1)*T),times(S,n-1))]
def decode(s,t,n):
    lanes=outputs(t,n)
    bits=[int(l<=s) for l in lanes]
    assert s==set().union(*(l for l,b in zip(lanes,bits) if b))
    return sum(b<<i for i,b in enumerate(bits))

def encode(s,caption):
    head=rle(s,'Knight addition',caption).splitlines()
    text=''
    for k,g in groupby(''.join(head[3:])):
        n=len(list(g))
        text+=(str(n) if n>1 else '')+k
    return '\n'.join(head[:3]+[text[i:i+70] for i in range(0,len(text),70)])+'\n'
def read(txt):
    head,body=txt.split('MAP')[1].split('\n',1)
    rule=bin(int.from_bytes(b64decode(head+'==',validate=True),'big'))[2:].zfill(512)
    live=set()
    x=y=0
    for m,c in re.findall(r'(\d*)([$ob])',''.join(body.split())):
        n=int(m or 1)
        if c=='$':
            x=0;y+=n
        else:
            if c=='o':live.update((x+i,y) for i in range(n))
            x+=n
    return rule,live

def direct(live,bits):
    candidates={(x+i,y+j) for x,y in live for i in (-1,0,1) for j in (-1,0,1)}
    out=set()
    for x,y in candidates:
        k=0
        for j in (y-1,y,y+1):
            for i in (x-1,x,x+1):
                k=2*k+((i,j) in live)
        if bits[k]=='1':out.add((x,y))
    return out

def replay(x,y,n,independent=False):
    t=(n-1)*T+468
    s=assemble(x,y,n)
    path=HERE/f'word-{n}-{x}-{y}.rle'
    data=encode(s,f'{n} bits. {x} + {y}. Read after {t+29} ticks.')
    if '--emit' in sys.argv:path.write_text(data,encoding='ascii')
    raw=path.read_text(encoding='ascii')
    assert raw==data
    bits,initial=read(raw)
    live=move(initial,(min(x for x,y in s),min(y for x,y in s)))
    assert s==live
    for i in range(t+29):
        live=direct(live,bits) if independent else step(live)
    z=decode(live,t,n)
    assert x+y==z
    for h in range(1,17):
        live=step(live)
        assert decode(live,t+h,n)==z
    print('PASS',x,'+',y,'=',z,'binary',format(z,'0'+str(n+1)+'b'),'after',t+29,'ticks',flush=True)

def main():
    for x,y,n in [(0,0,2),(1,2,2),(13,7,4),(15,1,4),(37,86,7)]:
        replay(x,y,n,(x,y)==(15,1))
    # Remove a clock pulse at the first gate. Never ignore stray cells.
    s=load((0,0,0),-29)-G(-29)
    assert evolve(s,497)[-1]!=goal((0,0,0),468)
    print('PASS missing-clock negative control')
if __name__=='__main__':main()
