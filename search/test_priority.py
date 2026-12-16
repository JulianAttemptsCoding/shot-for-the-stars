"""Offline consistency checks for the archived 91779 results."""
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import hypergeom

ROOT = Path(__file__).resolve().parent


def read(name):
    return pd.read_csv(ROOT/f'priority_{name}.csv')


class TestPriority(unittest.TestCase):
    def test_identifiers(self):
        stars = pd.read_csv(ROOT/'west_shortlist.csv', dtype={'region':str})
        w = stars[stars.region=='91779']
        m = read('members')
        self.assertEqual(set(m.source_id), set(w.source_id))
        self.assertEqual(len(m), 24)
        self.assertEqual(m[m.probable_match].source_id.nunique(), 22)
        self.assertFalse(m.dr3_id_hit.any() or m.dr4_id_hit.any())
        self.assertGreater(m.arcsec.min(), 60)
        self.assertTrue(set(read('targets').source_id) <= set(w.source_id))
        self.assertTrue(w.radial_velocity.isna().all())

    def test_catalogues(self):
        v = read('vizier')
        self.assertEqual(len(v), 10)
        self.assertEqual(v.rows.gt(0).sum(), 8)
        for t in (v,read('spectra')):
            self.assertEqual(t.within5.sum(), 0)
            self.assertGreater(t.nearest_arcsec.min(), 5)
        n = read('neighbors')
        self.assertEqual(n.loc[n.sep_deg.idxmin(),'name'], 'CWNU 3279')
        self.assertEqual(n.loc[n.motion_gap.idxmin(),'name'], 'HSC 1001')

    def test_counts_and_tails(self):
        t = read('controls')
        self.assertEqual(len(t),72)
        np.testing.assert_allclose(t.expected, t.ring/8)
        p = hypergeom.sf(t.inside-1, t.inside+t.ring+t.control_inside+t.control_ring,
                         t.inside+t.ring, t.inside+t.control_inside)
        np.testing.assert_allclose(t.local_p,p,rtol=1e-6)
        west = t[(t.field=='west') & (t.radius==8) & (t.tolerance==.16)]
        self.assertEqual(west.inside.tolist(), [21,12])
        self.assertEqual(west.original.tolist(), [21,0])

    def test_historical_distances(self):
        t = read('ward')
        self.assertEqual(t.dr2_id.nunique(),22)
        self.assertEqual(set(t.source_id),set(read('members').source_id))
        self.assertLess(t.match_arcsec.max(),.004)
        self.assertEqual(sum((t.r_lo<=3145)&(t.r_hi>=3145)),14)
        self.assertEqual(sum(abs(t.r_est-3145)<75),3)

    def test_scan(self):
        s = read('scan')
        self.assertEqual(len(s),8)
        np.testing.assert_allclose(s.local_p,(s.hits+1)/(s.trials+1))
        west = s[s.field=='west']
        self.assertTrue((west[west.faint==0].offset < .1).all())
        self.assertTrue((west[west.faint==1].offset > .5).all())


if __name__ == '__main__':
    unittest.main()
