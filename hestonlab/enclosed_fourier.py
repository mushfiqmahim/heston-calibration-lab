"""Analytic truncation and Simpson discretization error budgets for Lewis inversion.

The bounds apply to exact nodal values and exact arithmetic. Floating-point
roundoff and closed-form characteristic-function evaluation error are not
certified by this module.
"""
from math import factorial,comb
import numpy as np
from .pricing import characteristic


def integrated_variance_log_laplace(p,t,s):
    """log E exp(-s integral V dt) from the real CIR Riccati solution."""
    v,k,theta,xi,_=p
    if s<0 or t<0 or xi<=0:raise ValueError("Require s,t nonnegative and xi positive")
    d=np.sqrt(k*k+2*xi*xi*s)
    e=np.exp(-d*t)
    denom=d+k+(d-k)*e
    B=-2*s*(-np.expm1(-d*t))/denom
    A=2*k*theta/(xi*xi)*(np.log(2*d/denom)+(k-d)*t/2)
    return float(A+B*v)


def lewis_tail_bound(m,k,t,p,cutoff):
    """Absolute call-price error from discarding Fourier frequencies > cutoff."""
    if cutoff<=0:raise ValueError("Positive cutoff required")
    rho=p[4]
    if abs(rho)>=1:raise ValueError("Strictly nondegenerate correlation required")
    F=m.spot*np.exp((m.rate-m.dividend)*t)
    loglap=integrated_variance_log_laplace(p,t,(1-rho*rho)*cutoff*cutoff)
    return float(np.exp(-m.rate*t)*np.sqrt(F*k)*np.exp(loglap/2)/(np.pi*cutoff))


def lewis_simpson(m,k,t,p,tolerance=1e-5):
    """Return numerical price and analytic quadrature error budget (excludes roundoff)."""
    if tolerance<=0:raise ValueError("Positive error tolerance required")
    cutoff=16.
    while lewis_tail_bound(m,k,t,p,cutoff)>tolerance/2:
        cutoff*=2
        if cutoff>65536:raise RuntimeError("Unmanageable Fourier cutoff")
    tail=lewis_tail_bound(m,k,t,p,cutoff)
    F=m.spot*np.exp((m.rate-m.dividend)*t)
    scale=k*np.exp(-m.rate*t)/np.pi
    # For Y=log(S_T/K), |Y|^j exp(Y/2) <= (2j/e)^j (1+exp(Y)).
    moment=np.array([np.sqrt(F/k)]+[(2*j/np.e)**j*(1+F/k) for j in range(1,5)])
    coefficient=np.array([comb(4,j)*moment[4-j]*factorial(j+1) for j in range(5)])
    power=np.arange(2,7)/2
    left=[];right=[];quadrature_bound=0.
    u=0.
    while u<cutoff:
        bound=float(np.sum(coefficient/(u*u+.25)**power))
        # Error density <= (tolerance/2)/(1+u)^2 over the integral;
        # h<=1 gives a simple lower bound on the density on each panel.
        h=min(1.,cutoff-u,(2880*tolerance/(2*scale*bound*(u+2)**2))**.25)
        end=u+h
        if end<=u:raise RuntimeError("Step underflow")
        left.append(u);right.append(end)
        quadrature_bound+=scale*h**5*bound/2880
        u=end
    l,r=np.asarray(left),np.asarray(right)
    mid=(l+r)/2
    def integrand(u):
        z=u-.5j
        phase=np.exp((.5+1j*u)*np.log(m.spot/k))
        return np.real(phase*characteristic(z,t,p,m))/(u*u+.25)
    value=np.sum((r-l)*(integrand(l)+4*integrand(mid)+integrand(r))/6)
    price=m.spot*np.exp(-m.dividend*t)-scale*value
    return dict(price=float(price),cutoff=cutoff,panels=len(l),
                tail_bound=tail,discretization_bound=float(quadrature_bound),
                analytic_error_budget=float(tail+quadrature_bound))
