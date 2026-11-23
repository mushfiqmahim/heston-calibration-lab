import unittest
import numpy as np
from hestonlab.uncertainty import (whiten,residual_confidence,lr_calibration,lr_confidence,
                                   box_radius,continuous_cell_confidence,project_interval,drift_entropy_price_bound,
                                   directional_box_lower,drift_rectangle_price_bound)
from hestonlab.pricing import heston_calls,Market
from hestonlab.enclosed_fourier import lewis_simpson,integrated_variance_log_laplace


class UncertaintyTests(unittest.TestCase):
    def test_whitening_and_box(self):
        c=np.array([[2.,.7],[.7,1.]])
        x=np.array([1.,-2.])
        self.assertAlmostEqual(np.sum(whiten(x,c)**2),x@np.linalg.solve(c,x))
        for sign in [[1,1],[1,-1],[-1,1],[-1,-1]]:
            self.assertLessEqual(np.linalg.norm(whiten(x*np.array(sign),c)),box_radius(abs(x),c)+1e-12)

    def test_continuous_superset(self):
        c=np.eye(2)
        means=np.array([[.1,.2],[3.,3.]])
        obs=np.array([0.,0.])
        self.assertTrue(np.all(~residual_confidence(obs,means,c) |
                               continuous_cell_confidence(obs,means,np.ones_like(means),c)))

    def test_rank_likelihood(self):
        m=np.array([[0.],[2.],[4.]])
        c=np.eye(1)
        a=lr_calibration(m,c,draws=199,seed=2)
        mask=lr_confidence([2.],m,c,a)
        self.assertTrue(mask[1])
        self.assertEqual(project_interval(np.array([False,True,False]),[1,2,3]),(2.,2.))

    def test_entropy_price_modulus(self):
        v,a,xi,rho=.04,.03,.2,-.65
        p=lambda k:[v,k,v+a/k,xi,rho]
        k,t=np.meshgrid([90.,100.,110.],[.02,.25,1.,2.])
        for base,other in [(.4,.405),(2.,2.12),(5.,4.99)]:
            actual=np.abs(heston_calls(Market(),k,t,p(base),384,650.)-
                          heston_calls(Market(),k,t,p(other),384,650.))
            bound=drift_entropy_price_bound(p(base),abs(base-other),t,k,.03)
            self.assertTrue(np.all(actual<=bound))

    def test_directional_lower_bound(self):
        c=np.array([[2.,.7],[.7,1.]])
        obs=np.array([2.,-1.])
        centers=np.array([[0.,0.],[1.,2.]])
        box=np.array([[.2,.3],[.5,.7]])
        bound=directional_box_lower(obs,centers,box,c)
        rng=np.random.default_rng(3)
        for u in rng.uniform(-1,1,(100,2)):
            actual=np.linalg.norm(whiten(obs-centers-u*box,c),axis=1)
            self.assertTrue(np.all(bound<=actual+1e-12))

    def test_joint_drift_modulus(self):
        p=[.04,1.,.07,.2,-.65]
        q=[.04,1.02,.04+.031/1.02,.2,-.65]
        k,t=np.meshgrid([90.,100.,110.],[.02,.25,1.,2.])
        actual=np.abs(heston_calls(Market(),k,t,p,384,650.)-heston_calls(Market(),k,t,q,384,650.))
        bound=drift_rectangle_price_bound(p,.02,.001,t,k,.03)
        self.assertTrue(np.all(actual<=bound))

    def test_fourier_error_budget(self):
        p=[.04,2.,.05,.45,-.65]
        self.assertAlmostEqual(integrated_variance_log_laplace(p,1.,0.),0.)
        result=lewis_simpson(Market(),100.,.25,p,tolerance=1e-4)
        self.assertLessEqual(result["analytic_error_budget"],1e-4)
        self.assertLess(abs(result["price"]-heston_calls(Market(),100.,.25,p,512,1000.)),result["analytic_error_budget"])


if __name__=="__main__":unittest.main()
