import unittest

import numpy as np
from numpy.testing import assert_allclose

from discrete_vortex_method import camberline, ground_effect


class TestReferenceLift(unittest.TestCase):
    def test_prescribed_lift(self):
        for series, alpha, cl_ref in [("0012", -3., -.35), ("2212", 3., .58), ("2412", 0., 0.)]:
            n, c, U = 25, 1.8, 20.
            free = camberline(series, alpha, n, c=c, U_inf=U)
            r = ground_effect(series, alpha, .3*c, n, c=c, U_inf=U, cl_ref=cl_ref)

            # Independent Lagrange multiplier system from dvm_based_model.m.
            G = free.G
            a = np.ones((n, 1))
            K = np.block([[G.T @ G, a], [a.T, np.zeros((1, 1))]])
            rhs = np.r_[G.T @ free.R, .5*U*c*cl_ref]
            gamma = np.linalg.solve(K, rhs)[:-1]
            self.assertAlmostEqual(2*gamma.sum()/(U*c), cl_ref)
            self.assertAlmostEqual(r.cl_free, free.cl)
            self.assertEqual(r.cl_ref, cl_ref)
            assert_allclose(r.G @ r.gamma, G @ gamma, atol=1e-10)
            assert_allclose(r.R, G @ gamma, atol=1e-10)

            u, v = r.velocity(r.x_coll, r.y_coll)
            dx, dy = np.diff(r.x_panel), np.diff(r.y_panel)
            normal = (v*dx-u*dy)/np.hypot(dx, dy)
            assert_allclose(normal, G @ gamma - free.R, atol=1e-10)
            _, vy = r.velocity(np.linspace(-c, 2*c, 51), 0.)
            assert_allclose(vy, 0., atol=1e-12)

    def test_unmodified_and_far_field(self):
        r = ground_effect("2212", 3, .25, 100)
        self.assertIsNone(r.cl_ref)
        same = ground_effect("2212", 3, .25, 100, cl_ref=r.cl_free)
        assert_allclose(same.gamma, r.gamma, atol=1e-14)
        self.assertAlmostEqual(same.cl, .6641597278012387, places=12)
        far = ground_effect("2212", 3, 1e8, 100, cl_ref=.58)
        self.assertAlmostEqual(far.cl, .58, places=8)

    def test_scaling(self):
        a = ground_effect("2212", 3, .25, 100, cl_ref=.58)
        b = ground_effect("2212", 3, .5, 100, c=2., U_inf=20., rho=1.21, cl_ref=.58)
        self.assertAlmostEqual(a.cl, b.cl, places=12)
        assert_allclose(40*a.gamma, b.gamma, atol=1e-12)
        self.assertAlmostEqual(b.lift, 1.21*20**2*b.cl)

    def test_invalid_reference(self):
        for cl in (np.inf, -np.inf, np.nan, True, "0.52"):
            with self.assertRaises(ValueError):
                ground_effect("0012", 3, .25, cl_ref=cl)
