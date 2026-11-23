import unittest
import numpy as np
from hestonlab.pricing import Market,variance_swap,heston_calls
from hestonlab.identifiability import (drift_kernel,infer_mean_reversion,integrated_difference_bound,
                                      put_call_difference_bound,gaussian_tv_upper,two_point_risk_lower,
                                      matched_drift_stopped_bound,gaussian_minimax_risk_lower,
                                      log_transform_derivatives,recover_from_derivatives)
from hestonlab.pricing import characteristic


class IdentifiabilityTests(unittest.TestCase):
    def test_kernel_and_exact_recovery(self):
        for k in [.1,.5,4.,8.]:
            for a in [-.002,.03]:
                v0=.04
                p=[v0,k,v0+a/k,.45,-.65]
                t1,t2=.25,2.
                self.assertAlmostEqual(v0+a*drift_kernel(k,t2),variance_swap(p,t2),places=12)
                got=infer_mean_reversion(v0,t1,t2,variance_swap(p,t1),variance_swap(p,t2))
                np.testing.assert_allclose(got,[k,a,p[2]],rtol=1e-8,atol=1e-10)

    def test_matched_drift_bound_and_symmetry(self):
        p=[.04,.5,.10,.45,-.65];q=[.04,4.,.0475,.45,-.65]
        self.assertEqual(integrated_difference_bound(p,p,.1),0)
        self.assertAlmostEqual(integrated_difference_bound(p,q,.1),integrated_difference_bound(q,p,.1))
        for t in [.01,.1,.25]:
            actual=abs(heston_calls(Market(),100,t,p,512,1800.)-heston_calls(Market(),100,t,q,512,1800.))
            self.assertLess(actual,put_call_difference_bound(p,q,t,100,.03))
        for t in [.25/365,1/365,2/365]:
            actual=abs(heston_calls(Market(),100,t,p,512,1800.)-heston_calls(Market(),100,t,q,512,1800.))
            self.assertLess(actual,matched_drift_stopped_bound(p,q,t,100,.03))

    def test_two_point_risk(self):
        self.assertEqual(gaussian_tv_upper([0,0],.1),0)
        self.assertAlmostEqual(two_point_risk_lower(.02,0),.01)
        self.assertAlmostEqual(gaussian_tv_upper([.10],.10),.5)
        self.assertAlmostEqual(gaussian_minimax_risk_lower(.02,[0,0],.1),.01)

    def test_exact_transform_identification(self):
        from math import factorial
        for p in [[.04,2.,.05,.45,-.65],[.04,2.,.04,.45,-.65],
                  [.04,2.,.04,.45,0.],[.04,2.,.05,.45,0.]]:
            derivatives=log_transform_derivatives(p,.03)
            np.testing.assert_allclose(recover_from_derivatives(derivatives),p,atol=1e-10)
            t=.002
            for u in [.5,1.,2.]:
                expansion=sum(pol(1j*u)*t**i/factorial(i) for i,pol in enumerate(derivatives,1))
                self.assertLess(abs(np.log(characteristic(u,t,p,Market()))-expansion),1e-12)


if __name__=="__main__":unittest.main()
