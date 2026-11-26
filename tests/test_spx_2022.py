from datetime import date
import unittest

import numpy as np

from research.spx_2022 import BUDGET, split_chain, stratified, year_fraction


class SPXPilotTests(unittest.TestCase):
    def test_reference_strikes_excluded_from_calibration_and_scoring_pool(self):
        chain = {(strike, side): (9.5, 10.5)
                 for strike in range(94, 107) for side in ("call", "put")}
        # Exact synthetic parity with a forward of 100 at each strike.
        t = .1
        for strike in range(94, 107):
            offset = np.exp(-.03 * t) * (100 - strike)
            chain[strike, "call"] = (9.5 + offset, 10.5 + offset)
        records, intersect = split_chain(chain, 100, t)
        self.assertFalse(records)
        self.assertIsNone(intersect)  # Only seven strikes within 3%.
        chain = {(strike * .5, side): (9.5, 10.5)
                 for strike in range(188, 213) for side in ("call", "put")}
        for strike, side in chain:
            if side == "call":
                offset = np.exp(-.03 * t) * (100 - strike)
                chain[strike, side] = (9.5 + offset, 10.5 + offset)
        records, intersect = split_chain(chain, 100, t)
        self.assertTrue(intersect)
        self.assertEqual(len(records), 15)
        reserved = set(sorted({k for k, _ in chain}, key=lambda k: (abs(k-100), k))[:10])
        self.assertTrue(reserved.isdisjoint(round(r[1] * 100, 6) for r in records))

    def test_clocks_and_matched_count_selector(self):
        start, end = date(2022, 11, 25), date(2022, 12, 16)
        self.assertAlmostEqual(year_fraction(start, end, "SPX") * 365 * 24, 21 * 24 - 3.5)
        self.assertAlmostEqual(year_fraction(start, end, "SPXW") * 365 * 24, 21 * 24 + 3)
        for pool_size in (BUDGET, BUDGET + 5, BUDGET * 7):
            self.assertEqual(len(set(stratified(np.arange(pool_size)))), BUDGET)


if __name__ == "__main__":
    unittest.main()
