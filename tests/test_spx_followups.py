import unittest
import numpy as np
from research.spx_followups import black_otm, implied_vols, parity_discount


class FollowupTests(unittest.TestCase):
    def test_implied_vol_round_trip(self):
        k = np.array([.85, .95, 1.05, 1.15])
        t = np.array([.1, .5, 1., 1.5])
        vol = np.array([.30, .22, .18, .16])
        np.testing.assert_allclose(implied_vols(k, t, black_otm(k, t, vol)), vol, atol=1e-8)

    def test_implied_vol_rejects_impossible_prices(self):
        self.assertTrue(np.isnan(implied_vols(np.array([.9]), np.array([.5]), np.array([-.01])))[0])
        self.assertTrue(np.isnan(implied_vols(np.array([.9]), np.array([.5]), np.array([.95])))[0])

    def test_parity_discount_recovers_rate(self):
        t, rate, forward = .5, .045, 4000.
        d = np.exp(-rate * t)
        reference = [3900. + 25 * i for i in range(10)]
        chain = {}
        for k in reference:
            call_mid = 100. + max(forward - k, 0) * d
            put_mid = call_mid - d * (forward - k)
            chain[k, "call"] = (call_mid - .5, call_mid + .5)
            chain[k, "put"] = (put_mid - .5, put_mid + .5)
        est, est_rate, estimated = parity_discount(chain, reference, t)
        self.assertTrue(estimated)
        self.assertAlmostEqual(est_rate, rate, places=8)

    def test_parity_discount_falls_back_when_implausible(self):
        reference = [3900. + 25 * i for i in range(10)]
        chain = {(k, s): (1., 1.) for k in reference for s in ("call", "put")}
        _, rate, estimated = parity_discount(chain, reference, .5)
        self.assertFalse(estimated)
        self.assertEqual(rate, .03)


if __name__ == "__main__":
    unittest.main()
