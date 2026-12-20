"""Small direct checks on the raw-RLE box proof."""
import unittest
from itertools import combinations,product

from knight_box import RULE,contact,decode,encode,raw_checks,update


def direct(s):
    masks={}
    for x,y in s:
        for i,j in product(range(-1,2),repeat=2):
            pos=x+i,y+j
            masks[pos]=masks.get(pos,0) | (1<<(4+3*j+i))
    return {p for p,k in masks.items() if RULE[k]}


def distance(p,q):
    return max(abs(p[0]-q[0]),abs(p[1]-q[1]))


class BoxProof(unittest.TestCase):
    def test_isolate(self):
        raw_checks()
        universe=list(product(range(4),repeat=2))
        for n in range(1,6):
            for points in combinations(universe,n):
                kept=[p for p in points if any(p!=q and distance(p,q)<=2 for q in points)]
                expected=direct(points)
                self.assertEqual(expected,direct(kept))
                rows,x,y=update(encode(points))
                self.assertEqual(expected,{(i+x,j+y) for i,j in decode(rows)})
        # Distance two must be included. A threshold of one fails here.
        self.assertEqual(direct([(0,0),(0,2)]),{(-1,1),(1,1)})

    def test_late_contact(self):
        seed=((0,0),(0,2),(3,6),(4,5),(6,5))
        self.assertEqual(contact(seed,3),7)
        a,b=set(seed[:2]),set(seed[2:])
        whole=a|b
        for t in range(8):
            self.assertEqual(whole,a|b)
            self.assertEqual(min(distance(i,j) for i in a for j in b)<=2,t==7)
            a,b,whole=direct(a),direct(b),direct(whole)


if __name__=='__main__':
    unittest.main()
