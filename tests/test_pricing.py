import unittest
import numpy as np
from hestonlab.pricing import Market, bs_call, heston_calls, asian_payoffs, barrier_payoffs, variance_swap
from hestonlab.calibration import fit, encode, decode, select, information, ensemble_select
from hestonlab.reference import lewis_calls


class Tests(unittest.TestCase):
    def setUp(self):
        self.m = Market()
        self.p = np.array([.04,2.,.05,.45,-.65])

    def test_black_scholes_limit(self):
        k=np.array([80,90,100,110,120])
        np.testing.assert_allclose(heston_calls(self.m,k,1.,[.04,2.,.04,0.,-.5]),
                                   bs_call(self.m,k,1.,.2),atol=1e-8)

    def test_quadrature(self):
        k,t=np.meshgrid([75,100,125],[.25,.5,1.,2.])
        np.testing.assert_allclose(heston_calls(self.m,k,t,self.p),
                                   heston_calls(self.m,k,t,self.p,320,360.),atol=2e-4)

    def test_independent_ode_fourier_reference(self):
        m=Market(dividend=.012)
        k=np.array([75.,100.,125.])
        for p in (self.p,[.06,.4,.025,.6,-.8]):
            np.testing.assert_allclose(heston_calls(m,k,.25,p),
                                       lewis_calls(m,k,.25,p),atol=4e-6)

    def test_calibration(self):
        k,t=np.meshgrid([80.,90.,100.,110.,120.],[.25,.5,1.,2.])
        k,t=k.ravel(),t.ravel()
        prices=heston_calls(self.m,k,t,self.p)
        result=fit(self.m,k,t,prices,np.ones_like(k),[encode([.05,1.,.06,.5,-.5])])
        np.testing.assert_allclose(decode(result.x),self.p,atol=1e-5)

    def test_asian_single_monitor(self):
        rng=np.random.default_rng(1)
        z1=rng.standard_normal((80000,1));z2=rng.standard_normal((80000,1))
        pay=asian_payoffs(self.m,[.04,2.,.04,0.,0.],z1,z2)
        self.assertLess(abs(pay.mean()-bs_call(self.m,100.,1.,.2)),4*pay.std(ddof=1)/np.sqrt(len(pay)))

    def test_variance_swap(self):
        self.assertAlmostEqual(variance_swap([.04,2.,.04,.4,-.5]),.04)

    def test_barrier_monotonicity(self):
        rng=np.random.default_rng(11)
        z1,z2=[rng.standard_normal((1000,32)) for _ in range(2)]
        low=barrier_payoffs(self.m,self.p,z1,z2,barrier=70.)
        high=barrier_payoffs(self.m,self.p,z1,z2,barrier=85.)
        self.assertTrue(np.all(low>=high))
        self.assertTrue(np.all(barrier_payoffs(self.m,self.p,z1,z2,barrier=100.)==0))

    def test_design_reduces_local_variance(self):
        j=np.random.default_rng(3).normal(size=(20,5))
        g=np.arange(5.)
        initial=np.arange(6)
        ids=select(j,initial,3,"c-optimal",np.random.default_rng(2),g)
        self.assertEqual(len(set(ids)),9)
        self.assertLess(g@np.linalg.solve(information(j,ids),g),
                        g@np.linalg.solve(information(j,initial),g))
        np.testing.assert_array_equal(ids,ensemble_select([(j,g)],initial,3))

    def test_default_quadrature_short_maturity(self):
        m,p=Market(),(.04,2.,.04,.5,-.7)
        k=np.array([80.,90.,100.,110.,120.])
        for t in (1/365,7/365):
            default=heston_calls(m,k,t,p)
            refined=heston_calls(m,k,t,p,1024,8000.)
            self.assertTrue(np.all(default>=-1e-10))
            np.testing.assert_allclose(default,refined,atol=1e-5)

    def test_default_quadrature_unchanged_for_longer_maturities(self):
        m,p=Market(),(.04,2.,.04,.5,-.7)
        k,t=np.meshgrid(np.arange(75.,126.,5.),[.1,.25,1.,2.])
        np.testing.assert_array_equal(heston_calls(m,k,t,p),heston_calls(m,k,t,p,160,180.))

if __name__=="__main__":
    unittest.main()
