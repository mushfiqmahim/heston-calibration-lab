import unittest

from hestonlab.box_confidence import Quote, confidence_projection
from hestonlab.pricing import Market
from research.spx_expiry import carry_without_target


class FollowupTests(unittest.TestCase):
    def test_log_forward_interpolation_and_extrapolation(self):
        forwards = {.25: 100, .75: 121}
        self.assertAlmostEqual(carry_without_target(.5, forwards), 110)
        self.assertAlmostEqual(carry_without_target(1., forwards), 133.1)

    def test_outer_projection_retains_unknown_boxes_and_rejects_impossible(self):
        box = ((.03, .05), (1, 2), (.04, .05), (.4, .5), (-.7, -.6))
        quotes = [Quote(100, .5, 10, .1)] * 2

        def unavailable(*args, **kwargs):
            raise ArithmeticError()

        def impossible(*args, **kwargs):
            return {"lower": 0., "upper": 1.}

        retained = confidence_projection(Market(), box, quotes, 3, enclose=unavailable)
        self.assertEqual(retained["projection"], retained["initial"])
        self.assertEqual(retained["pricing_failures"], 3)
        rejected = confidence_projection(Market(), box, quotes, 3, enclose=impossible)
        self.assertIsNone(rejected["projection"])
        self.assertEqual(rejected["rejected"], 1)
