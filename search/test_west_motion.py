"""Independent recovery checks using Astropy Cartesian space velocities."""
import unittest
from tempfile import TemporaryDirectory
from pathlib import Path
from unittest.mock import patch
import shutil
import west_motion
import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from west_motion import vectors, difference, circular


def endpoint(ra, dec, distance, velocity):
    position = SkyCoord(ra*u.deg, dec*u.deg, distance=distance*u.kpc).cartesian.xyz
    s = SkyCoord(x=position[0], y=position[1], z=position[2],
                 v_x=velocity[0]*u.km/u.s, v_y=velocity[1]*u.km/u.s, v_z=velocity[2]*u.km/u.s,
                 representation_type='cartesian', differential_type='cartesian')
    s = SkyCoord(s.icrs.spherical, frame='icrs')
    return vectors(np.array([ra, dec, s.pm_ra_cosdec.value, s.pm_dec.value, 1/distance]))


class VelocityTest(unittest.TestCase):
    def test_common_velocity_and_injected_offset(self):
        a, b = (20., 57.), (17., 58.)
        u1, u2 = SkyCoord([a,b], unit='deg').cartesian.xyz.value.T
        normal = np.cross(u1, u2)
        normal /= np.linalg.norm(normal)
        v = np.array([-12., 35., -67.])
        for delta in (0., -3., 5.):
            first = endpoint(*a, 2.9, v + 80*u1)
            second = endpoint(*b, 3.3, v - 100*u2 + delta*normal)
            raw, _, _ = difference(first, second, 2.9, 3.3)
            self.assertAlmostEqual(raw, delta, places=6)

    def test_published_table(self):
        with TemporaryDirectory() as folder:
            root = Path(folder)
            for name in ('west_motion_stars.csv', 'west_endpoints.csv'):
                shutil.copyfile(west_motion.ROOT/name, root/name)
            with patch.object(west_motion, 'ROOT', root), patch('builtins.print'):
                west_motion.main()
            name = 'west_hsc_shear.csv'
            self.assertEqual((root/name).read_bytes(), (west_motion.ROOT/name).read_bytes())

    def test_rotation_direction(self):
        np.testing.assert_allclose(circular(np.array([1.,0.,0.]), 3.), [0,236,0])
        np.testing.assert_allclose(circular(np.array([0.,1.,0.]), 8.15),
                                   np.array([236.,236.,0.])/np.sqrt(2))

    def test_shear_recovery(self):
        a, b = [vectors(np.array([ra, 57., 0., 0., .33])) for ra in [20.,17.]]
        def projected(sight):
            v = circular(sight, 3.)
            return sight, (v - sight*(v @ sight))/(3*4.74047046), 1/3
        raw, rotation, residual = difference(projected(a[0]), projected(b[0]), 3., 3.)
        self.assertGreater(abs(rotation), .01)
        self.assertAlmostEqual(residual, 0., places=10)


if __name__ == '__main__':
    unittest.main()
