import unittest

from research.box_confidence_sweep import DOMAINS, project, tree


class ConfidenceSweepTests(unittest.TestCase):
    def test_tree_is_a_closed_partition(self):
        cells = tree(DOMAINS["baseline"])
        self.assertEqual(len(cells), 15)
        for i in range(7):
            parent, lo, hi = cells[i], cells[2*i+1], cells[2*i+2]
            for (a, b), (c, d), (e, f) in zip(parent, lo, hi):
                self.assertEqual((c, f), (a, b))
                self.assertLessEqual(e, d)

    def test_budget_retains_unevaluated_children_and_missing_prices(self):
        targets = [(0., 1.), (0., .5), (.5, 1.), (0., .25), (.25, .5), (.5, .75), (.75, 1.)]
        prices = [(None, None)] * 7
        prices[2] = ((2., 3.), None)
        self.assertEqual(project(targets, prices, [0., 0.], (0, 1), 1), (0., 1.))
        self.assertEqual(project(targets, prices, [0., 0.], (0, 1), 3), (0., .5))
        self.assertEqual(project(targets, prices, [0., 0.], (0, 1), 7), (0., .5))
