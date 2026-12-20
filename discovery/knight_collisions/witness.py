"""Export compact input patterns. Independent verification lives in check.py."""
from kinetics import A, J, MAP, ROOT, norm, path, shift, transform

PAIR = J | shift(transform(J,4),(0,10))
THRUST = norm(path(PAIR,13)[13])
SIX = frozenset([(0,0),(0,6),(2,1),(2,5),(3,2),(3,4)])

def rle(s,label,comment):
    s = norm(s)
    x,y = map(max,zip(*s))
    body = '$'.join(''.join('o' if (a,b) in s else 'b' for a in range(x+1)).rstrip('b') for b in range(y+1))+'!'
    header = f'#N {label}\n#C {comment}\nx = {x+1}, y = {y+1}, rule = MAP{MAP}\n'
    return header+'\n'.join(body[i:i+64] for i in range(0,len(body),64))+'\n'

def emit(name,s,label,comment):
    (ROOT/(name+'.rle')).write_text(rle(s,label,comment),encoding='ascii')

def main():
    coast = A(-32) | shift(transform(A(-32),4),(0,10))
    emit('coast',coast,'Two Knights on approach','First shared neighborhood at tick 32. Axial ship from tick 45.')
    emit('contact',PAIR,'Two Knights at first contact','The input pair evolves into an axial ship in 13 ticks.')
    emit('axial',THRUST,'Axial ship','Moves two columns right in five ticks.')
    emit('six',SIX,'Six-cell axial trigger','Enters the same axial orbit after one tick.')

if __name__ == '__main__':
    main()
