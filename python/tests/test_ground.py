import unittest

import numpy as np
from numpy.testing import assert_allclose

from discrete_vortex_method import camberline, ground_effect


class TestGroundEffect(unittest.TestCase):
    def test_one_vortex(self):
        for angle in (-4, 2, 4):
            for h in (0.15, 0.25, 0.5, 1., 3.):
                r = ground_effect("0000", angle, h, panels=1)
                s = np.sin(np.deg2rad(angle))
                k = (16*h**2 + 1 - 8*h*s)/(16*h**2 - 4*h*s)
                self.assertAlmostEqual(r.y_vort[0], h)
                self.assertAlmostEqual(r.gamma[0], k*np.pi*s)
                self.assertAlmostEqual(r.cl/r.cl_free, k*(1 - k*s/(4*h)))

    def test_rotation(self):
        for angle in (-6, 0, 6):
            r = ground_effect("4412", angle, 0.53, 50, c=1.8)
            f = camberline("4412", angle, 50, c=1.8)
            def ds(a):
                return np.hypot(np.diff(a.x_panel), np.diff(a.y_panel))
            assert_allclose(ds(r), ds(f), atol=1e-14, rtol=0)
            self.assertAlmostEqual(r.y_panel[-1], 0.53 - 1.35*np.sin(np.deg2rad(angle)))
            self.assertAlmostEqual((3*r.y_panel[0] + r.y_panel[-1])/4, 0.53)

    def test_normal_velocity(self):
        for series in ("0012", "2212", "4412"):
            for angle in (-6, 0, 3, 8):
                r = ground_effect(series, angle, 0.18, 100, U_inf=20.)
                _, v = r.velocity(np.linspace(-2, 3, 201), 0.)
                assert_allclose(v, 0., atol=1e-13)
                u, v = r.velocity(r.x_coll, r.y_coll)
                dx, dy = np.diff(r.x_panel), np.diff(r.y_panel)
                normal = (dx*v - dy*u)/np.hypot(dx, dy)
                assert_allclose(normal, 0., atol=1e-9)

    def test_wall_pressure(self):
        # Integrate wall pressure over the real line using x = c(1/2 + tan(theta)).
        theta, w = np.polynomial.legendre.leggauss(240)
        theta *= np.pi/2
        c, U, rho = 1.7, 23., 1.18
        for angle in (-5, 3, 6):
            r = ground_effect("2212", angle, 0.35*c, 50, c=c, U_inf=U, rho=rho)
            u, _ = r.velocity(c*(0.5 + np.tan(theta)), 0.)
            pressure = 0.5*rho*(U**2 - u**2)
            lift = (w @ (pressure / np.cos(theta)**2))*c*np.pi/2
            self.assertAlmostEqual(lift, r.lift, places=7)

    def test_limits(self):
        zero = ground_effect("0012", 0, 0.1)
        self.assertEqual(zero.cl, 0.)
        far = ground_effect("2212", 3, 1e7)
        self.assertAlmostEqual(far.cl, far.cl_free, places=8)
        ref = ground_effect("2212", 3, 0.25)
        scaled = ground_effect("2212", 3, 0.5, c=2., U_inf=20., rho=1.2)
        self.assertAlmostEqual(ref.cl, scaled.cl)
        assert_allclose(scaled.gamma, 40*ref.gamma)

    def test_clearance(self):
        for height in (-0.1, 0, 0.05, np.nan, np.inf):
            with self.assertRaises(ValueError):
                ground_effect("0012", 0, height, panels=1)
        with self.assertRaises(ValueError):
            ground_effect("2212", 8, 0.1)
        r = ground_effect("0012", 4, 0.25)
        with self.assertRaises(ValueError):
            r.velocity(r.x_vort, r.y_vort)
