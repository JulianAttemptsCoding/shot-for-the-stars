"""Two-input, two-clock pulse half adder in the original rule."""
from pathlib import Path
from itertools import product
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'knight_circuit'))
from network import apart, A, step, move, rle
if not __debug__:raise RuntimeError('Enable assertions')
def B(t):return frozenset((x,10-y) for x,y in A(t))
def D(t):return frozenset((y+15,x-24) for x,y in A(t+1))
def E(t):return move(A(t+1),(-12,-4))
def times(v,k):return (v[0]*k,v[1]*k)
def evolve(s,n):
    results=[s]
    for _ in range(n):results.append(step(results[-1]))
    return results

AX=evolve(A(0)|B(0),18)[13:]
assert AX[-1]==move(AX[0],(2,0)) and list(map(len,AX[:5]))==[14,9,16,18,7]
def carry(t):
    q,r=divmod(t-13,5)
    return move(AX[r],(2*q,0))
def start(word,t):
    x,y=word
    return D(t)|E(t)|(A(t) if x else frozenset())|(B(t) if y else frozenset())
def output(word,t):
    x,y=word
    return E(t) if x!=y else carry(t) if x*y else frozenset()
def delta(f,T):
    a,b=min(f(T)),min(f(0))
    return a[0]-b[0],a[1]-b[1]
def separate(active,streams):
    for i,(s,d) in enumerate(streams):
        j=int(abs(d[1])>abs(d[0]))
        assert abs(d[j])>2+max(p[j] for p in s)-min(p[j] for p in s)
        for z,e in streams[:i]+[(active,(0,0))]:
            if not apart(s,d,z,e):return False
    return True

def clock_proof(inputs,outputs,bits,ready,final,read,M):
    assert M%40==0 and M>read
    states={w:ready(w,0) for w in product((0,1),repeat=bits)}
    for t in range(M):
        if t>=read:assert all(s==final(w,t) for w,s in states.items())
        stream=[]
        for lanes,T in ((inputs,-M),(outputs,M)):
            for f in lanes:
                s=f(t+T)
                d=delta(f,T)
                assert move(s,d)==f(t+2*T)
                assert step(s)==f(t+T+1)
                stream.append((s,d))
        active=frozenset().union(*states.values())
        if not separate(active,stream):return False
        states={k:step(s) for k,s in states.items()}
    assert all(s==final(w,M) for w,s in states.items())
    return True

def write_and_test(tag,words,ready,final,M,delay=179,pad=29):
    end=delay+M*(len(words)-1)
    s=frozenset().union(*(ready(w,-pad-M*i)for i,w in enumerate(words)))
    raw=rle(s,tag,'Input '+','.join(''.join(map(str,w)) for w in words)+
            f'. Read tick {pad+delay}, then every {M}.')
    p=HERE/(tag+'.rle')
    if '--emit' in sys.argv:p.write_text(raw,encoding='ascii')
    assert p.read_text(encoding='ascii')==raw
    size=len(s)
    for _ in range(end+pad):s=step(s)
    want=frozenset().union(*(final(w,end-M*i) for i,w in enumerate(words)))
    assert s==want
    print(tag,'read',end+pad,'population',size,'to',len(s))
def main():
    assert clock_proof((A,B,D,E),(E,carry),2,start,output,179,200)
    assert all(len(A(t))>=9 for t in range(8))
    for w in product((0,1),repeat=2):
        assert len(start(w,-29))==9*(2+sum(w))
        write_and_test('add-'+''.join(map(str,w)),[w],start,output,200)
    write_and_test('add-stream',[(1,1),(1,0),(0,1),(0,0),(1,1)],start,output,200)
    # If the clock phase is changed by only one tick, the empty case must no
    # longer be trusted. Test the complete mapping, including all-zero input.
    wrong=[]
    for w in product((0,1),repeat=2):
        shifted=(start(w,-29)-E(-29))|E(-28)
        if evolve(shifted,208)[-1]!=output(w,179):wrong.append(w)
    assert wrong
    print('PASS every finite binary input stream at spacing 200. One-tick failures',wrong)
if __name__=='__main__':main()
