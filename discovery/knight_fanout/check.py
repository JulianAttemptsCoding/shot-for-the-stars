"""Second engine for the two-clock copy construction and its controls."""
from pathlib import Path
from base64 import b64decode
from itertools import groupby
import sys,re
import copygate as proof
HERE=Path(__file__).resolve().parent
if not __debug__:raise RuntimeError('Use Python with assertions')

def read(txt):
    head,body=txt.split('MAP')[1].split('\n',1)
    values=bin(int.from_bytes(b64decode(head.strip()+'==',validate=True),'big'))[2:].zfill(512)
    body=''.join(body.split())
    assert len(values)==512 and values[0]=='0' and re.fullmatch(r'([0-9]*[ob$])+!',body)
    x=y=0
    cells=set()
    for n,ch in re.findall(r'(\d*)([ob$])',body):
        n=int(n or 1)
        if ch=='$':y+=n;x=0
        else:
            if ch=='o':cells.update((x+j,y) for j in range(n))
            x+=n
    return values,cells

bits,initial=read((HERE.parent/'knight_collisions/julian.rle').read_text(encoding='utf8'))
def update(s):
    hood={(x+i,y+j) for x,y in s for i in range(-1,2) for j in range(-1,2)}
    out=set()
    for x,y in hood:
        k=0
        for v in (y-1,y,y+1):
            for u in (x-1,x,x+1):
                k=2*k+((u,v) in s)
        if bits[k]=='1':out.add((x,y))
    return out

def shift(s,dx,dy):return {(x+dx,y+dy) for x,y in s}
def origin(s):return min(p[0] for p in s),min(p[1] for p in s)
def normal(s):
    a,b=origin(s)
    return shift(s,-a,-b)
states=[initial]
for _ in range(8):states.append(update(states[-1]))
assert states[8]==shift(initial,2,1)
def j(t):
    n,r=divmod(t,8)
    return shift(states[r],2*n,n)
def a(t):return j(t+5)
def b(t):return {(1-y,x-5) for x,y in j(t)}
def c(t):return {(x-9,1-y) for x,y in j(t)}
def encode(s,label,caption):
    pts=normal(s)
    m,n=max(x for x,y in pts)+1,max(y for x,y in pts)+1
    line='$'.join(''.join('o' if (x,y) in pts else 'b' for x in range(m)).rstrip('b') for y in range(n))+'!'
    data=''
    for key,g in groupby(line):
        size=len(list(g))
        data+=(str(size) if size>1 else '')+key
    return f'#N {label}\n#C {caption}\nx = {m}, y = {n}, rule = MAP{proof.KEY}\n'+''.join(data[i:i+68]+'\n' for i in range(0,len(data),68))

pulse={}
for value in (0,1):
    pulse[value]=[b(0)|c(0)|(a(0) if value else set())]
    for i in range(31):pulse[value].append(update(pulse[value][-1]))
    assert pulse[value][13]==(a(13)|c(13) if value else set())

def expect(t,count,value):
    s=a(t) if value else set()
    if 0<=t<count*32:s=set()
    for i in range(count):
        q=t-32*i
        if q<0:f=b(q)|c(q)
        elif q<32:f=pulse[value][q]
        elif value:f=c(q)
        else:f=set()
        new=shift(f,8*i,4*i)
        assert not s&new
        s.update(new)
    return s

def verify(name,word,k):
    M=64*(k+1)
    t0=-21
    end=(len(word)-1)*M+(k-1)*32+13
    def sample(t):
        return set().union(*(expect(t-i*M,k,int(x)) for i,x in enumerate(word)))
    start=sample(t0)
    assert len(start)==9*(2*k*len(word)+word.count('1'))
    out=HERE/(name+'.rle')
    text=encode(start,name,f'Input {word}, {k+1} outputs. First read at tick {34+32*(k-1)}, every {M} ticks thereafter.')
    if '--emit' in sys.argv:out.write_text(text,encoding='ascii')
    assert out.read_text(encoding='ascii')==text
    table,s=read(text)
    assert table==bits and s==normal(start)
    s=shift(s,*origin(start))
    for t in range(t0,end+17):
        assert s==sample(t),(name,t)
        if t==end:
            expected=set()
            for i,v in enumerate(word):
                if v=='0':continue
                u=t-i*M
                expected |= a(u)
                for h in range(k):expected |= shift(c(u),0,8*h)
            assert s==expected
            print(name,'input population',len(start),'read',t-t0,'output Knights',word.count('1')*(k+1))
        s=update(s)

def main():
    assert proof.array_proof(32)
    assert [proof.train_bound(i,32) for i in (1,2,3,7,999999)]==[128,192,256,512,64000000]
    assert min(map(len,states))==9
    for case in [('off','0',1),('copy','1',1),('four','1',3),('four-off','0',3),
                 ('eight','1',7),('stream','10110',3),('sixteen','1',15)]:
        verify(*case)
    # Shortening the distance between three sites corrupts both test inputs.
    for x in (0,1):
        L=24
        start=proof.start(x,3,L,-16)
        s=start
        for _ in range(16+2*L+13):s=update(s)
        assert s!=proof.end(x,3,L,2*L+13)
        print('failed pitch-24 control',x,len(s))
    print('PASS')
if __name__=='__main__':main()
