import unittest
from hestonlab.pricing import Market,heston_calls
from hestonlab.interval_pricing import interval_call


class IntervalPricingTests(unittest.TestCase):
    def test_reference_enclosed(self):
        p=[.04,2.,.05,.45,-.65]
        ref=float(heston_calls(Market(),100.,.25,p,512,1000.))
        r=interval_call(Market(),100.,.25,p,tolerance=1e-3,dps=30)
        self.assertLessEqual(r["lower"],ref)
        self.assertGreaterEqual(r["upper"],ref)
        self.assertLessEqual(r["analytic_error_upper"],1e-3)

    def test_unsupported_branch_fails_closed(self):
        with self.assertRaises(ValueError):
            interval_call(Market(),100.,1.,[.04,.1,.1,1.,.7])

    def test_parameter_box_encloses_two_points(self):
        p=[.04,2.,.05,.45,-.65]
        box=[(x-1e-6,x+1e-6) for x in p]
        r=interval_call(Market(),100.,.5,box,tolerance=1e-3,dps=30)
        for params in [p,[x+1e-6 for x in p],[x-1e-6 for x in p]]:
            ref=float(heston_calls(Market(),100.,.5,params,512,1000.))
            self.assertTrue(r["lower"]<=ref<=r["upper"])

    def test_centered_enclosure(self):
        import numpy as np
        p=np.array([.04,2.,.05,.45,-.65])
        width=abs(p)*.001
        lo,hi=p-width,p+width
        result=interval_call(Market(),100.,.5,list(zip(lo,hi)),tolerance=1e-3,dps=30,centered=True)
        self.assertLess(result["width"],result["direct_width"]/10)
        for params in [p,lo,hi]:
            ref=float(heston_calls(Market(),100.,.5,params,512,1000.))
            self.assertTrue(result["lower"]<=ref<=result["upper"])


if __name__=="__main__":unittest.main()
