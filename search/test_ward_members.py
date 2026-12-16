"""Verify archived results independently of the catalogue parser and sky matcher."""
import unittest
from collections import Counter

import numpy as np
from priority_inputs import CACHE, FIELDS
from test_priority import read


class TestWard(unittest.TestCase):
    def test_membership(self):
        w = read('ward_matches')
        a = read('ward2')
        self.assertEqual(len(w),22)
        self.assertEqual(len(a),312)
        self.assertEqual(a.source_id.nunique(),312)
        self.assertEqual(set(w.dr2_source_id),set(read('ward').dr2_id))
        self.assertTrue(set(w.dr2_source_id).isdisjoint(a.source_id))
        self.assertFalse(w.in_any_ward.any() or w.in_ward2.any())
        links = read('ward_links')
        self.assertEqual(links.dr2_source_id.nunique(),24)
        self.assertFalse(links.in_ward.any())
        primary = links[links.primary]
        self.assertEqual(set(zip(primary.dr4_source_id,primary.dr2_source_id)),
                         set(zip(w.dr4_source_id,w.dr2_source_id)))

    def test_nearest_pairs(self):
        a = read('ward2')
        w = read('ward_matches')
        ra,dec = np.radians([a.ra,a.dec])
        x,y = np.radians([w.ra,w.dec])[:,:,None]
        h = np.sin((dec-y)/2)**2 + np.cos(dec)*np.cos(y)*np.sin((ra-x)/2)**2
        arcmin = np.degrees(2*np.arcsin(np.sqrt(h)))*60
        np.testing.assert_allclose(arcmin.min(axis=1),w.separation_arcmin,atol=1e-8)
        np.testing.assert_array_equal(a.source_id.to_numpy()[arcmin.argmin(axis=1)],w.nearest_ward2_dr2)
        self.assertAlmostEqual(arcmin.min(),7.18124,places=5)
        x,y = np.radians(FIELDS['west'][:2])
        dist = np.arccos(np.sin(y)*np.sin(dec)+np.cos(y)*np.cos(dec)*np.cos(ra-x))
        np.testing.assert_allclose(np.degrees(dist)*60,a.from_seed_arcmin,atol=1e-7)
        self.assertGreater(a.from_seed_arcmin.min(),13.9)

    @unittest.skipUnless((CACHE/'ward_all.tsv').exists(),'full VizieR cache absent')
    def test_raw_catalogue(self):
        wanted = set(read('ward_links').dr2_source_id.astype(str))
        two = set()
        counts = Counter()
        with (CACHE/'ward_all.tsv').open(encoding='utf8') as f:
            for line in f:
                pair = line.split()
                if len(pair)!=2 or not pair[0].isdigit():
                    continue
                source, group = pair
                self.assertNotIn(source,wanted)
                counts[group]+=1
                if group=='2':
                    two.add(source)
        self.assertEqual(counts.total(),1775465)
        self.assertEqual(len(counts),109)
        self.assertEqual(two,set(read('ward2').source_id.astype(str)))


if __name__ == '__main__':
    unittest.main()
