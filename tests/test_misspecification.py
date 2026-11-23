import unittest
import numpy as np
from hestonlab.pricing import Market,heston_calls,variance_swap
from hestonlab.misspecification import bates_calls,log_qv_target,log_contract_target


class MisspecificationTests(unittest.TestCase):
    def test_zero_jumps(self):
        k,t=np.meshgrid([80,100,120],[.25,1.,2.])
        p=[.04,2.,.05,.45,-.65]
        np.testing.assert_allclose(bates_calls(Market(),k,t,p,0.,-.1,.12),
                                   heston_calls(Market(),k,t,p,320,360.),atol=1e-10)
        self.assertAlmostEqual(log_qv_target(p,0.,-.1,.12),variance_swap(p))
        self.assertAlmostEqual(log_contract_target(p,0.,-.1,.12),variance_swap(p))

    def test_jump_variance_distinction(self):
        p=[.04,2.,.05,.45,-.65]
        self.assertAlmostEqual(log_qv_target(p,1.,-.1,.12)-variance_swap(p),.0244)
        self.assertNotAlmostEqual(log_qv_target(p,1.,-.1,.12),log_contract_target(p,1.,-.1,.12))


if __name__=="__main__":unittest.main()
