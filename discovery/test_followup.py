"""Offline checks on the 17 December follow-up evidence."""
import unittest
from math import isclose
from test_results import read
from precedent import decode, shape, evolve
from seeds import variants, anchor
from rule_family import family


class Followup(unittest.TestCase):
    def test_rule_antecedents(self):
        rows=read('shape_audit.csv')
        self.assertEqual(len(set(r['rule'] for r in rows)),4)
        for r in rows:
            s=shape(r['seed'])
            self.assertIn(anchor(s)[0],set(variants(shape('2o$o$bo2$bo!'))))
            self.assertNotEqual(evolve(s,set(decode(r['rule']))),set())
        self.assertEqual(sum(int(r['period']) for r in read('speed_audit.csv')),9056)
        self.assertTrue(all(not r['matching_ticks'] for r in read('speed_audit.csv')))
        self.assertEqual(family(),70)

    def test_mass_function(self):
        seen=set()
        for r in read('wide/mass_review.csv'):
            p,k,e=map(float,(r['period'],r['semi_amplitude_primary'],r['eccentricity']))
            f=1.036149e-7*p*k**3*(1-e*e)**1.5
            self.assertTrue(isclose(f,float(r['mf']),rel_tol=.0001))
            self.assertGreater(f,.4)
            for m in (.7,1.,1.5):
                x=float(r[f'min_for_{m}'])
                self.assertAlmostEqual(x**3/(x+m)**2,float(r['mf']),places=8)
            seen.add(r['source_id'])
        self.assertEqual(len(seen),10)
        for table in ('wide/primaries.csv','../triples/targets.csv'):
            self.assertTrue(seen.isdisjoint(r['source_id'] for r in read(table)))

    def test_projection(self):
        t=read('wide/outer_limits.csv')
        self.assertEqual(len(t),9)
        self.assertAlmostEqual(float(t[0]['projected_speed']),.22869,places=5)
        self.assertAlmostEqual(float(t[3]['radial_allowance']),.1319,places=4)
        self.assertEqual(t[4]['possible_at_central_values'],'False')
        self.assertEqual(len(read('wide/extra_candidates.csv')),10)
