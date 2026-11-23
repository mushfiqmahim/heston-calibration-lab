"""Independent Riccati ODE + Lewis inversion reference for European calls."""
import numpy as np
from scipy.integrate import solve_ivp
from .pricing import quadrature


def riccati_cf(u, maturity, p, market):
    """Numerical affine transform, without closed-form branch choices."""
    u=np.asarray(u,complex)
    shape=u.shape
    u=u.ravel()
    n=len(u)
    v0,kappa,theta,xi,rho=p
    def rhs(_,y):
        d=y[:n]
        return np.r_[-.5*(u*u+1j*u)+(rho*xi*1j*u-kappa)*d+.5*xi*xi*d*d,
                      kappa*theta*d+1j*u*(market.rate-market.dividend)]
    sol=solve_ivp(rhs,(0,maturity),np.zeros(2*n,complex),method="DOP853",
                  rtol=2e-10,atol=2e-12)
    if not sol.success:
        raise RuntimeError(sol.message)
    d,c=sol.y[:n,-1],sol.y[n:,-1]
    return np.exp(c+d*v0).reshape(shape)


def lewis_calls(market,strikes,maturity,p,nodes=260,cutoff=260.):
    """Lewis half-shift inversion with numerically integrated characteristic function."""
    strikes=np.asarray(strikes,float)
    x,w=quadrature(nodes,cutoff)
    s,r,q=market.spot,market.rate,market.dividend
    phi=riccati_cf(x-.5j,maturity,p,market)
    phase=np.exp(1j*np.log(s/strikes[...,None])*x)
    integral=np.sum(w*np.real(phase*phi)/(x*x+.25),axis=-1)
    return s*np.exp(-q*maturity)-np.exp(-r*maturity)*np.sqrt(s*strikes)*integral/np.pi
