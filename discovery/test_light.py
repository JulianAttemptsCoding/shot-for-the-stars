"""Offline checks for the period conflict and smaller generators."""
import unittest
from family_search import connected, walk, bits, free, RULE, J, variants, anchor, evolve, seed
from seeds import step
from test_results import read


def independent_tick(s,rule):
    cells={(x+i,y+j) for x,y in s for i in (-1,0,1) for j in (-1,0,1)}
    return {(x,y) for x,y in cells if sum(1<<(8-k) for k in range(9)
           if (x+k%3-1,y+k//3-1) in s) in rule}


class Light(unittest.TestCase):
    def test_smaller(self):
        self.assertFalse(any(b and r for b,r in zip(bits,RULE)))
        self.assertFalse(any(bits[k] for k in range(512) if k.bit_count()<=2))
        for n,num in [(2,5),(3,31)]:
            seeds=connected(n)
            self.assertEqual(len(seeds),num)
            for s in seeds:
                total=0
                for kind,mask,*_ in walk(s,0,0,{}):
                    self.assertIn(kind,('fixed','empty'))
                    total+=1<<(32-mask.bit_count())
                self.assertEqual(total,2**32)
        phases=set()
        s=J
        for _ in range(8):
            phases.update(variants(s))
            s=step(s)
        masks=[]
        for start,change,delay in [(((0,0),(0,2),(0,4),(1,5)),(0,3,'c'),7),
                                  (((0,0),(0,4),(1,1),(2,3)),(1,3,'y'),5)]:
            on=1<<free.index(change)
            rule={i for i in range(512) if RULE[i] or bits[i]&on}
            leaves=[r for r in walk(start,0,0,{},limit=1) if r[0]=='move' and r[2]==on]
            self.assertEqual(len(leaves),1)
            masks.append(leaves[0][1])
            s=set(start)
            first=None
            for t in range(delay+9):
                if anchor(s)[0] in phases and first is None:
                    first=t
                nxt=independent_tick(s,rule)
                self.assertEqual(nxt,evolve(s,rule))
                s=nxt
            self.assertEqual(first,delay)
            for name in ('short','long'):
                s=seed(name)
                for _ in range(17):
                    self.assertEqual(independent_tick(s,rule),step(s))
                    s=step(s)
        self.assertEqual(masks,[45,33685504])
        self.assertFalse(masks[0]&masks[1])
        self.assertEqual(2**28+2**30-2**26,1275068416)

    def test_clocks(self):
        data={r['solution_type']:r for r in read('wide/checks/sb1details.csv')
              if r['source_id']=='5258142235029970816'}
        a,b=data['SB1'],data['EclipsingBinary']
        p,q=float(a['period']),float(b['period'])
        self.assertFalse(b['period_error'])
        self.assertAlmostEqual(p/q,5.89792753,places=7)
        self.assertAlmostEqual((q-p/6)*1440,39.36463,places=4)
        self.assertAlmostEqual(1/abs(1/q-6/p),92.848975,places=5)
        self.assertGreater(abs(p-6*q),87*float(a['period_error']))
        # Compare frequency sum and difference with simple daily aliases.
        for n in (1,2,4):
            self.assertGreater(abs(1/q+1/p-n),.27)
            self.assertGreater(abs(1/q-1/p-n),.27)
