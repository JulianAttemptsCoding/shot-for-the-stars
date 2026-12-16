"""Independent checks on the western candidate follow-up, using saved inputs."""
import unittest
import itertools
import numpy as np

from priority_bound import bound
from priority_chem import scatter
from test_priority import read


class Followup(unittest.TestCase):
    def test_overlap_by_enumerating_subsets(self):
        # Independently minimize the variance over every size-12 subset.
        # Even let the other 300 stars take the best possible distance.
        d = read('ward').r_est.to_numpy()
        smallest = np.inf
        subsets = itertools.combinations(d,12)
        for chunk in itertools.batched(subsets,10000):
            x = np.asarray(chunk)
            mean = np.clip(x.mean(axis=1),3144.5,3145.5)
            deviations = x-mean[:,None]
            ss = (deviations**2).sum(axis=1) + deviations.sum(axis=1)**2/300
            smallest = min(smallest,ss.min())
        self.assertGreater(smallest,312*75.5**2)
        self.assertGreaterEqual(smallest, bound(d)[11]*312*75.5**2)
        self.assertEqual(sum(bound(d)<=1),11)
        for t in read('overlap').itertuples():
            self.assertEqual(sum(bound(d,t.shift_pc)<=1), t.maximum_possible)

    def test_spectra(self):
        flags = read('rvs_flags')
        self.assertEqual(set(flags.source_id), set(read('ward').source_id))
        self.assertEqual(flags.has_rvs.value_counts().to_dict(), {0:6,1:7,2:9})
        self.assertTrue(flags.rv_median.isna().all())
        self.assertEqual((flags.has_epoch_rvs==1).sum(),21)
        self.assertTrue((flags.external_apparent_grvs.dropna()>14).all())
        a = read('archives')
        self.assertEqual(len(a),5)
        self.assertEqual(a.within5.sum(),0)
        self.assertGreater(a.nearest_arcsec.min(),9)

    def test_crosswalk(self):
        t = read('crosswalk')
        self.assertEqual(len(t),22)
        self.assertEqual(set(t.dr4_source_id),set(read('members').source_id))
        self.assertEqual(set(t.dr2_source_id),set(read('ward').dr2_id))
        self.assertEqual(set(t.loc[t.spectroscopy_target,'dr4_source_id']),set(read('targets').source_id))
        self.assertTrue(t.phot_g_mean_mag.is_monotonic_increasing)

    def test_iron(self):
        data = read('iron')
        self.assertEqual(set(data.source_id),set(read('ward').source_id))
        t = read('iron_test')
        self.assertEqual(len(t),8)
        for cool, rows in t.groupby('cool'):
            x = data[data.teff_gspphot<7000] if cool else data
            self.assertTrue((rows.n==len(x)).all())
            mad = (x.feh_gspphot-x.feh_gspphot.median()).abs().median()
            np.testing.assert_allclose(rows.mad,mad,atol=1e-6)
            self.assertAlmostEqual(scatter(x.feh_gspphot.to_numpy()),mad)
        self.assertTrue((t.count_le/t.trials>.3).all())


if __name__ == '__main__':
    unittest.main()
