"""Offline checks of the released measurements, independent of cached FITS files."""
import unittest
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.time import Time

ROOT = Path(__file__).resolve().parent


def read(name):
    return pd.read_csv(ROOT/(name+'.csv'))


class AliasTest(unittest.TestCase):
    def test_raw_light_curve(self):
        d = read('flux')
        e = read('eclipses')
        self.assertEqual(len(d),27053)
        self.assertEqual(e.groupby('sector').size().to_dict(),{7:4,34:4,61:4,88:4,111:1})
        self.assertTrue((e.offset_pixels<.22).all())
        for col in ['small','main','large']:
            depth = np.array([1-d[col][abs(d.t-x)<.012].median() for x in e.mid])
            self.assertGreater(depth[e.deep].min()-depth[~e.deep].max(),.06)
            # Check for an unaccounted deep dip on any date.
            low = d.t[d[col]<.75].to_numpy()
            self.assertLess(abs(low[:,None]-e.mid.to_numpy()).min(axis=1).max(),.15)

    def test_cycle_numbers_from_first_two_sectors(self):
        e = read('eclipses')
        a = e.mid.to_numpy()
        # Count the orbits between first and second sectors by same-depth intervals.
        estimate = ((a[2]-a[0])+(a[3]-a[1]))/2
        cycles = np.rint((a[4:8]-a[:4])/estimate)
        np.testing.assert_array_equal(cycles,[56]*4)
        period = np.mean((a[4:8]-a[:4])/cycles)
        np.testing.assert_array_equal(np.rint((a-a[0])*2/period),e.k)
        self.assertLess(abs(e.forecast_min.iloc[8:]).max(),1.5)
        self.assertLess(abs(e.oc_sec).max(),26)
        self.assertLess(np.ptp(read('fits').period),.000003)

    def test_orbit(self):
        r = read('orbit').iloc[0]
        self.assertEqual(int(read('screen').source_id.iloc[0]),3037915310035746432)
        self.assertAlmostEqual(r.gaia_eb_days/r.tess_days,48,delta=.003)
        self.assertLess(abs(r.tess_days-r.dr4_sb2_days),r.dr4_sb2_error)
        self.assertAlmostEqual(r.m1_sin3i/r.m2_sin3i,r.k2_kms/r.k1_kms,places=7)
        self.assertAlmostEqual(r.m1_sin3i+r.m2_sin3i,
            1.03615e-7*(r.k1_kms+r.k2_kms)**3*r.tess_days*(1-r.eccentricity**2)**1.5,places=4)

    def test_qlp(self):
        q = read('qlp')
        self.assertEqual(len(q),15)
        self.assertTrue(q.k.is_unique)
        self.assertNotIn(114,q.k.to_list())
        self.assertLess(q.crossing_gap_min.max(),31)
        self.assertLess(q.difference_min.abs().max()*60,33)
        np.testing.assert_allclose(q.mid_cutout,read('eclipses').set_index('k').loc[q.k,'mid'],rtol=0,atol=1e-8)
        for _, group in q.groupby('deep'):
            p = np.polyfit(group.k/2,group.mid_qlp,1)[0]
            self.assertAlmostEqual(p,13.14011,delta=.000002)

    def test_infrared(self):
        ir = read('infrared')
        self.assertEqual(len(ir),296)
        hit = abs(ir.hours)<1.5
        self.assertEqual(hit.sum(),7)
        self.assertEqual(ir.visit[hit].nunique(),6)
        for col in ['w1','w2']:
            np.testing.assert_array_equal(hit,ir[col]>.2)
        self.assertEqual(sum(hit & (ir.t<read('eclipses').mid.min())),3)

    def test_predictions(self):
        d = read('predictions')
        self.assertTrue((d.k.diff().dropna()==1).all())
        np.testing.assert_allclose(d.bjd_tdb.diff(2).dropna(),read('orbit').tess_days.iloc[0],atol=1e-8)
        utc = Time(d.geocentric_utc.to_numpy(dtype=str),format='iso',scale='utc')
        self.assertTrue((abs(utc.tdb.jd-d.bjd_tdb)*86400<510).all())


if __name__=='__main__':
    unittest.main()
