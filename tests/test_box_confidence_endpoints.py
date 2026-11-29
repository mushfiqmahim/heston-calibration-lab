import unittest
from unittest.mock import patch

from mpmath import iv

from hestonlab.box_confidence import target_bounds
from research.box_confidence_endpoints import DOMAINS, search


class TestEndpointSearch(unittest.TestCase):
    def test_unpriced_boxes_preserve_the_domain_endpoints(self):
        bounds = DOMAINS["baseline"]
        midpoint = [(a + b) / 2 for a, b in bounds]
        inner = {"target": target_bounds([(x, x) for x in midpoint])}
        expected = target_bounds(bounds)
        with patch("research.box_confidence_endpoints.witness", return_value=inner), \
             patch("research.box_confidence_endpoints.residual", return_value=(iv.mpf(0), iv.mpf(0), 2)):
            for sign, index in ((1, 0), (-1, 1)):
                *_, result = search(("baseline", "short", sign, 4))
                self.assertEqual(result["outer"], expected[index])
                self.assertEqual(result["checked"], 4)
                self.assertEqual(result["pricing_failures"], 8)
