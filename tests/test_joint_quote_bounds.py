import unittest

from mpmath import iv

from hestonlab.joint_quote_bounds import joint_bounds


class JointQuoteTests(unittest.TestCase):
    def test_shared_gradient_detects_incompatible_quotes(self):
        box = ((1, 3), (1, 1), (2, 2), (.5, .5), (-.5, -.5))
        model = dict(center_parameters=["2", "1", "2", "0.5", "-0.5"],
                     center_quadrature_interval=(2, 2),
                     quadrature_gradient_intervals=[(1, 1)] + [(0, 0)]*4,
                     analytic_error_upper=0)
        # Both prices individually lie in [1,3], but both are the same function.
        lower, _ = joint_bounds(box, [model, model], [1, 3], 1, iv.mpf(1))
        self.assertGreater(float(lower), 1.99999)

    def test_target_bound_keeps_an_exact_feasible_point(self):
        box = ((1, 3), (1, 1), (2, 2), (.5, .5), (-.5, -.5))
        model = dict(center_parameters=["2", "1", "2", "0.5", "-0.5"],
                     center_quadrature_interval=(2, 2),
                     quadrature_gradient_intervals=[(1, 1)] + [(0, 0)]*4,
                     analytic_error_upper=0)
        lower, (lo, hi) = joint_bounds(box, [model, model], [2, 2], 1, iv.mpf(".01"))
        self.assertEqual(float(lower), 0)
        self.assertLess(lo, 2)
        self.assertGreater(hi, 2)
        self.assertLess(hi - lo, .1)
        _, suggested_target, axis = joint_bounds(
            box, [model, model], [2, 2], 1, iv.mpf(".01"), suggest_split=True)
        self.assertEqual(suggested_target, (lo, hi))
        self.assertEqual(axis, 0)
