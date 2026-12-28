import unittest

import numpy as np
from numpy.testing import assert_allclose

from discrete_vortex_method import camberline


class TestDVM(unittest.TestCase):
    def test_one_vortex(self):
        r = camberline("0012", 4, 1)
        self.assertAlmostEqual(r.x_vort[0], 0.25)
        self.assertAlmostEqual(r.x_coll[0], 0.75)
        self.assertAlmostEqual(r.cl, 2*np.pi*np.sin(np.deg2rad(4)))

    def test_symmetric_section(self):
        for n in (4, 12, 50):
            for alpha in (-5, 0, 5):
                r = camberline("0012", alpha, n)
                self.assertAlmostEqual(r.cl, 2*np.pi*np.sin(np.deg2rad(alpha)))

    def test_naca2212(self):
        r = camberline("2212", 3, 100)
        self.assertAlmostEqual(r.cl, 0.52442058, places=8)
        # The saved run used c/N to normalize each panel load.
        idx = [0, 24, 49, 74, 99]
        assert_allclose(r.x_coll[idx], [0.000185, 0.143714, 0.496074, 0.850733, 0.999938],
                        atol=5e-7, rtol=0)
        assert_allclose(100*r.panel_cl[idx], [0.341129, 1.053794, 0.676238, 0.244844, 0.000249],
                        atol=5e-7, rtol=0)

    def test_matlab_placement(self):
        r = camberline("4412", 5, 50, placement="matlab")
        self.assertAlmostEqual(r.cl, 0.998334073, places=9)
        assert_allclose(r.G @ r.gamma, r.R, atol=1e-12, rtol=0)

    def test_thickness(self):
        a = camberline("2208", 3, 24)
        b = camberline("2214", 3, 24)
        assert_allclose(a.gamma, b.gamma)

    def test_scaling(self):
        a = camberline("2412", 2, 32)
        b = camberline("2412", 2, 32, c=2., rho=1.2, U_inf=30.)
        assert_allclose(b.gamma, 60*a.gamma)
        assert_allclose(b.G @ b.gamma, b.R, atol=1e-12, rtol=0)
        self.assertAlmostEqual(a.cl, b.cl)
        self.assertAlmostEqual(b.lift, 0.5*1.2*30**2*2*b.cl)

    def test_invalid_inputs(self):
        for code in ("1012", "01", "0412", "ABCD", 12):
            with self.assertRaises(ValueError):
                camberline(code, 2)
        for args in (dict(panels=0), dict(panels=2.5), dict(c=-1), dict(rho=np.nan),
                     dict(U_inf=0), dict(placement="surface")):
            with self.assertRaises(ValueError):
                camberline("0012", 2, **args)
