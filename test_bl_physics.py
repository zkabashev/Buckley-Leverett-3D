"""Checks for bl_physics.  Run with:  python -m unittest -v"""

import math
import unittest

import numpy as np

import bl_physics as phys

VISCOSITIES = (0.2, 1.0, 10.0)


class WelgeTest(unittest.TestCase):
    def test_matches_closed_form_for_quadratic_corey(self):
        # For N_w = N_o = 2 the tangent point is S_n* = sqrt(M / (1 + M)), M = mu_w / mu_o.
        for mu_w in VISCOSITIES:
            m = mu_w / phys.MU_O
            expected = phys.S_WC + phys.DS * math.sqrt(m / (1.0 + m))
            self.assertAlmostEqual(phys.welge(mu_w)[0], expected, places=9)

    def test_chord_slope_equals_tangent_slope(self):
        for mu_w in VISCOSITIES:
            s_shock, v_shock = phys.welge(mu_w)
            self.assertAlmostEqual(float(phys.dfw_dsw(s_shock, mu_w)), v_shock, places=6)

    def test_analytic_derivative(self):
        sw = np.linspace(phys.S_WC + 0.01, phys.S_INJ - 0.01, 50)
        h = 1e-6
        for mu_w in VISCOSITIES:
            numeric = (phys.fractional_flow(sw + h, mu_w) - phys.fractional_flow(sw - h, mu_w)) / (2 * h)
            np.testing.assert_allclose(phys.dfw_dsw(sw, mu_w), numeric, rtol=1e-6)


class ExactBuckleyLeverettTest(unittest.TestCase):
    def test_water_in_place_equals_water_injected(self):
        # Before breakthrough everything injected (rate 1) is still inside.
        x = np.linspace(0.0, 1.0, 200001)
        for mu_w in VISCOSITIES:
            t = 0.5 / phys.welge(mu_w)[1]
            stored = np.sum(phys.bl_exact(x, t, mu_w) - phys.S_WC) * (x[1] - x[0])
            self.assertAlmostEqual(stored, t, places=4)

    def test_is_self_similar_in_x_over_t(self):
        xi = np.linspace(0.0, 4.0, 400)
        a = phys.bl_exact(xi * 0.2, 0.2, 1.0)
        b = phys.bl_exact(xi * 0.9, 0.9, 1.0)
        np.testing.assert_allclose(a, b, atol=1e-12)

    def test_states_either_side_of_the_front(self):
        s_shock, v_shock = phys.welge(1.0)
        t = 0.3
        self.assertAlmostEqual(float(phys.bl_exact(v_shock * t * (1 - 1e-9), t, 1.0)), s_shock, places=5)
        self.assertEqual(float(phys.bl_exact(v_shock * t * (1 + 1e-9), t, 1.0)), phys.S_WC)
        self.assertEqual(float(phys.bl_exact(0.0, t, 1.0)), phys.S_INJ)
        self.assertEqual(float(phys.bl_exact(0.5, 0.0, 1.0)), phys.S_WC)


class ExactHeatTest(unittest.TestCase):
    def test_is_self_similar_in_x_over_sqrt_t(self):
        eta = np.linspace(0.0, 3.0, 200)
        a = phys.heat_exact(eta * math.sqrt(0.1), 0.1, 0.05)
        b = phys.heat_exact(eta * math.sqrt(0.8), 0.8, 0.05)
        np.testing.assert_allclose(a, b, atol=1e-12)

    def test_satisfies_the_heat_equation(self):
        alpha, h = 0.05, 1e-3
        x, t = np.meshgrid(np.linspace(0.05, 0.9, 30), np.linspace(0.1, 0.9, 30))
        u = lambda xx, tt: phys.heat_exact(xx, tt, alpha)
        u_t = (u(x, t + h) - u(x, t - h)) / (2 * h)
        u_xx = (u(x + h, t) - 2 * u(x, t) + u(x - h, t)) / h ** 2
        # Tolerance covers the truncation error of the finite differences.
        np.testing.assert_allclose(u_t, alpha * u_xx, rtol=1e-3, atol=1e-4)

    def test_front_level(self):
        t, alpha = 0.4, 0.05
        self.assertAlmostEqual(float(phys.heat_exact(phys.heat_front(t, alpha), t, alpha)),
                               math.erfc(1.0), places=12)


class CarriedHeatTest(unittest.TestCase):
    """Heat that is carried by a flow as well as conducted (Ogata-Banks)."""

    def test_no_flow_is_pure_conduction(self):
        x, t = np.meshgrid(np.linspace(0.0, 1.0, 40), np.linspace(0.0, 1.0, 40))
        np.testing.assert_allclose(phys.heat_exact(x, t, 0.05, 1e-12),
                                   phys.heat_exact(x, t, 0.05), atol=1e-10)

    def test_satisfies_the_convection_diffusion_equation(self):
        alpha, v, h = 0.03, 1.4, 1e-3
        x, t = np.meshgrid(np.linspace(0.05, 0.9, 30), np.linspace(0.1, 0.9, 30))
        u = lambda xx, tt: phys.heat_exact(xx, tt, alpha, v)
        u_t = (u(x, t + h) - u(x, t - h)) / (2 * h)
        u_x = (u(x + h, t) - u(x - h, t)) / (2 * h)
        u_xx = (u(x + h, t) - 2 * u(x, t) + u(x - h, t)) / h ** 2
        np.testing.assert_allclose(u_t + v * u_x, alpha * u_xx, rtol=2e-3, atol=2e-3)

    def test_boundary_and_initial_state(self):
        t = np.linspace(0.0, 1.0, 21)
        np.testing.assert_array_equal(phys.heat_exact(0.0, t, 0.02, 2.0), 1.0)
        np.testing.assert_array_equal(phys.heat_exact(np.linspace(0.01, 1.0, 20), 0.0, 0.02, 2.0), 0.0)

    def test_front_is_carried_at_speed_v(self):
        # Far from the inlet the profile is a spreading step centred on x = v t.
        # There theta = 1/2 + 1 / (2 sqrt(pi) b) to leading order, b = v sqrt(t / alpha).
        alpha, v, t = 0.002, 2.0, 0.3
        b = v * math.sqrt(t / alpha)
        self.assertAlmostEqual(float(phys.heat_exact(v * t, t, alpha, v)),
                               0.5 + 0.5 / (math.sqrt(math.pi) * b), places=4)

    def test_strong_flow_does_not_overflow(self):
        # exp(v x / alpha) alone would be exp(40000) here.
        x, t = np.meshgrid(np.linspace(0.0, 1.0, 101), np.linspace(0.0, 1.0, 101))
        theta = phys.heat_exact(x, t, 1e-4, 4.0)
        self.assertTrue(np.all(np.isfinite(theta)))
        self.assertTrue(np.all((theta >= 0.0) & (theta <= 1.0 + 1e-12)))
        self.assertTrue(np.all(np.diff(theta, axis=1) <= 1e-12))    # falls with x

    def test_scaled_erfc_branches_agree(self):
        z = np.array([24.999999, 25.0])
        a, b = phys._erfcx(z)
        self.assertAlmostEqual(a / b, 1.0, places=6)


class SolverTest(unittest.TestCase):
    def test_converges_to_exact_solution_without_diffusion(self):
        errors = []
        for nx in (100, 200, 400):
            x, t, s = phys.solve_bl(1.0, 0.0, nx=nx, n_out=11)
            errors.append(np.mean(np.abs(s[:, 3] - phys.bl_exact(x, t[3], 1.0))))
        self.assertLess(errors[1], 0.7 * errors[0])
        self.assertLess(errors[2], 0.7 * errors[1])
        self.assertLess(errors[2], 2e-3)

    def test_stays_within_physical_bounds(self):
        for mu_w in VISCOSITIES:
            for eps in (0.0, 0.02):
                _, _, s = phys.solve_bl(mu_w, eps, n_out=21)
                self.assertGreaterEqual(s.min(), phys.S_WC - 1e-12)
                self.assertLessEqual(s.max(), phys.S_INJ + 1e-12)

    def test_water_in_place_equals_water_injected(self):
        # Rate-controlled inlet: holds with or without capillary diffusion.
        for eps in (0.0, 0.005, 0.05):
            x, t, s = phys.solve_bl(1.0, eps, n_out=21)
            k = 6                                         # t = 0.3, before breakthrough
            stored = np.sum(s[1:, k] - phys.S_WC) * (x[2] - x[1])
            self.assertAlmostEqual(stored, t[k], places=6)

    def test_small_diffusion_approaches_exact_solution(self):
        errors = []
        for eps in (0.02, 0.005, 0.001):
            x, t, s = phys.solve_bl(1.0, eps, n_out=11)
            errors.append(np.mean(np.abs(s[:, 3] - phys.bl_exact(x, t[3], 1.0))))
        self.assertLess(errors[1], errors[0])
        self.assertLess(errors[2], errors[1])

    def test_without_convection_it_is_the_heat_equation(self):
        alpha = 0.02
        x, t, s = phys.solve_bl(1.0, alpha, convect=False)
        theta = phys.normalised_sat(s)
        exact = phys.heat_exact(x[:, None], t[None, :], alpha)
        self.assertLess(np.max(np.abs(theta - exact)[:, 20:]), 3e-3)


if __name__ == "__main__":
    unittest.main()
