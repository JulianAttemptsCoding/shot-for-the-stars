"""Offline regression checks for the two 17 December research results."""
import csv
import re
import unittest
from collections import Counter
from math import asin, cos, degrees, hypot, radians, sin, sqrt

from seeds import ROOT, J, MAP, variants, step
from verify_seed import tick


def read(name):
    with (ROOT/name).open(encoding='utf8') as stream:
        return list(csv.DictReader(stream))


def parse(name):
    text=(ROOT/name).read_text()
    assert 'rule = MAP'+MAP in text
    x=y=0
    cells=set()
    for count,op in re.findall(r'(\d*)([ob$])',text.splitlines()[-1]):
        n=int(count or 1)
        if op=='$':
            y+=n
            x=0
        else:
            if op=='o':
                cells.update((x+i,y) for i in range(n))
            x+=n
    return cells


class ResearchTest(unittest.TestCase):
    def test_generators(self):
        self.assertEqual(parse('../julian/julian.rle'),J)
        short=parse('short.rle')
        for initial,first in [(short,2),(parse('long.rle'),9)]:
            states=[initial]
            for _ in range(first+8):
                self.assertEqual(tick(states[-1]),step(states[-1]))
                states.append(step(states[-1]))
            self.assertEqual(min(variants(states[first-2])),min(variants(short)))
            self.assertEqual(min(variants(states[first+4])),min(variants(J)))
            dx,dy=[min(p[i] for p in states[-1])-min(p[i] for p in states[first]) for i in (0,1)]
            self.assertEqual(sorted([abs(dx),abs(dy)]),[1,2])
            self.assertEqual({(x+dx,y+dy) for x,y in states[first]},states[-1])

    def test_census(self):
        self.assertFalse(any(r['outcome']=='unknown' or
                             (int(r['cells'])<5 and r['outcome']=='moves')
                             for r in read('seed_check.csv')))
        counts=Counter()
        for r in read('five_counts.csv'):
            counts[r['outcome']]+=int(r['translation_classes'])
        self.assertEqual(sum(counts.values()),59350)
        self.assertEqual(counts['moves'],16)
        self.assertEqual(counts['unknown'],0)

    def test_pair_geometry_and_prior_links(self):
        parent=read('wide/primaries.csv')
        ids={r['source_id'] for r in parent}
        self.assertEqual(len(ids),2400)
        self.assertTrue(ids.isdisjoint(r['source_id'] for r in read('../triples/targets.csv')))
        audit=read('wide/audit.csv')
        self.assertEqual(len(audit),11)
        self.assertEqual(sum(r['prior_link']=='open' for r in audit),2)
        for r in audit:
            self.assertIn(r['primary'],ids)
            a,b,c,d=[radians(float(r[k])) for k in ['ra','dec','ra2','dec2']]
            sep=7200*degrees(asin(sqrt(sin((b-d)/2)**2+cos(b)*cos(d)*sin((a-c)/2)**2)))
            self.assertAlmostEqual(sep,float(r['sep']),places=6)
            self.assertLess(float(r['mass_floor']),2)
            self.assertAlmostEqual(float(r['mass_floor']),float(r['vt'])**2*float(r['au'])/1774)
            if r['delta_rv']:
                self.assertAlmostEqual(float(r['delta_rv']),float(r['rv2'])-float(r['gamma']))
                self.assertAlmostEqual(float(r['sigma_rv']),hypot(float(r['rv2_err']),float(r['gamma_err'])))
