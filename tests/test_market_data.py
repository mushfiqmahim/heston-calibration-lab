import unittest
import numpy as np
from hestonlab.pricing import Market,heston_calls
from hestonlab.market_data import normalize_quotes,calibrate_snapshot


class MarketDataTests(unittest.TestCase):
    def test_synthetic_parity_roundtrip(self):
        m=Market(spot=100.,rate=.03,dividend=.012)
        p=[.04,2.,.05,.45,-.65]
        rows=[]
        for t in [.5,1.,2.]:
            for k in np.arange(85.,116.,5.):
                call=float(heston_calls(m,k,t,p))
                put=call-m.spot*np.exp(-m.dividend*t)+k*np.exp(-m.rate*t)
                for side,price in [("C",call),("P",put)]:
                    rows.append(dict(maturity=t,strike=k,type=side,bid=price-.001,ask=price+.001))
        _,parity=normalize_quotes(rows)
        for r in parity:
            self.assertAlmostEqual(r["forward"],100*np.exp(.018*r["maturity"]),places=8)
            self.assertAlmostEqual(r["discount"],np.exp(-.03*r["maturity"]),places=8)
        fit=calibrate_snapshot(rows)
        np.testing.assert_allclose(fit["parameters"],p,atol=1e-5)
        self.assertLess(fit["holdout_normalized_rmse"],1e-8)


if __name__=="__main__":
    unittest.main()
