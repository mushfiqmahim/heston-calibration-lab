import unittest
from hestonlab.sharp_rate import leading_scaled_log_gap,scaled_log_transform


class SharpRateTests(unittest.TestCase):
    def test_scaled_coefficients(self):
        for rho in [-.65,0.]:
            p=[.04,.5,.10,.45,rho];q=[.04,4.,.0475,.45,rho]
            exponent,coeff=leading_scaled_log_gap(p,q,1.3)
            t=1e-4
            value=(scaled_log_transform(p,t,1.3)-scaled_log_transform(q,t,1.3))/t**(exponent/2)
            self.assertLess(abs(value-coeff)/abs(coeff),.06)


if __name__=="__main__":unittest.main()
