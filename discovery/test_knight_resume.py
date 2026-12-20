"""Finite certificates for the two exceptional leaves of knight_resume.py."""
import ast
import base64
import csv
import unittest
from itertools import product

from family_search import bits, free, ROOT, RULE
from precedent import shape
from test_light import independent_tick


def shift(cells, dx=0, dy=0):
    return {(x+dx,y+dy) for x,y in cells}


def rows(name):
    with (ROOT/name).open() as f:
        return list(csv.DictReader(f))


class Extension(unittest.TestCase):
    def checked_step(self, s, mask, enabled):
        # Reconstruct the exact queried classes by scanning the padded rectangle.
        xs,ys = zip(*s)
        result = set()
        for x,y in product(range(min(xs)-1,max(xs)+2),range(min(ys)-1,max(ys)+2)):
            k = sum(1<<n for n in range(9) if (x+n%3-1,y+n//3-1) in s)
            self.assertFalse(bits[k] & ~mask)
            self.seen |= bits[k]
            if RULE[k] or bits[k]&enabled:
                result.add((x,y))
        self.assertFalse(RULE[0] or bits[0])
        opposite = {k for k in range(512) if RULE[k] or bits[k] & (enabled | ~mask)}
        self.assertEqual(result,independent_tick(s,opposite))
        return result

    def trajectory(self, kind, names, ticks):
        r, = [r for r in rows('knight_leaves.csv') if r['kind']==kind]
        mask,enabled = int(r['mask']),int(r['enabled'])
        labels = {f'{"BS"[b]}{n}{letter}' for i,(b,n,letter) in enumerate(free)
                  if enabled>>i&1}
        self.assertEqual(labels,set(names.split()))
        states = [set(ast.literal_eval(r['start']))]
        name = 'mover58' if kind=='move' else 'puffer36'
        _,header,code = (ROOT/(name+'.rle')).read_text().splitlines()
        self.assertEqual(set(shape(code)),states[0])
        data = base64.b64decode(header.split('MAP')[1]+'==',validate=True)
        self.assertEqual(len(data),64)
        for k in range(512):
            self.assertEqual(data[k//8] >> (7-k%8) & 1, bool(RULE[k] or bits[k]&enabled))
        self.seen = 0
        for _ in range(ticks):
            states.append(self.checked_step(states[-1],mask,enabled))
        self.assertEqual(self.seen,mask)
        return states,mask,enabled

    def test_puffer(self):
        states,m,a = self.trajectory('open','B3r B5c S4q S4w S7e',96)
        self.assertEqual(states[0],{(0,0),(0,4),(1,1),(1,3)})
        self.assertEqual(m.bit_count(),19)
        tile = {(0,0),(0,2),(0,4),(2,-2),(2,6),(4,0),(4,2),(4,4)}
        initial = tile
        gaps = []
        for j in range(36):
            head = shift(states[24+j],12)
            self.assertEqual(states[60+j],tile | head)
            gaps.append(min(x for x,y in head)-max(x for x,y in tile))
            self.assertGreaterEqual(12+min(x for x,y in tile)-max(x for x,y in tile),3)
            tile = self.checked_step(tile,m,a)
            self.assertEqual(tile==initial,(j+1)%4==0)
        self.assertEqual(min(gaps),4)
        self.assertEqual(states[96],initial | shift(initial,12) | shift(states[24],24))

    def test_period_and_extra_rules(self):
        states,m,a = self.trajectory('move','B3r B4k B4w B6n S4k',59)
        self.assertEqual(states[0],{(0,0),(1,1),(1,4),(2,3)})
        self.assertEqual(states[59],shift(states[1],dy=-2))
        def normalize(s):
            return frozenset(shift(s,-min(x for x,y in s),-min(y for x,y in s)))
        self.assertEqual(len({normalize(s) for s in states[:59]}),59)
        old = [(int(r['mask']),int(r['enabled'])) for r in rows('more_paths.csv')]
        unknown = [1<<i for i in range(32) if not m>>i&1]
        self.assertEqual(len(unknown),8)
        rules = [a|sum(b*c for b,c in zip(unknown,vals)) for vals in product((0,1),repeat=8)]
        self.assertEqual(sum(not any(v&n==e for n,e in old) for v in rules),112)


if __name__=='__main__':
    unittest.main()
