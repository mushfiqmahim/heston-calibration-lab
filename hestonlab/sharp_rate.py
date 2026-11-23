"""Scaled short-time Riccati expansion for the matched-drift model pair."""
import numpy as np
from scipy.integrate import solve_ivp


def scaled_log_transform(p,t,u,carry=0.):
    """log CF of log(S_T/S0)/sqrt(T) using an ODE on [0,1]."""
    v,k,theta,xi,rho=p
    eps=np.sqrt(t)
    w=1j*u
    A=w*w/2-eps*w/2
    b=eps*rho*xi*w-eps*eps*k
    c=eps*eps*xi*xi/2
    def rhs(s,y):
        d=y[0]
        return [A+b*d+c*d*d,eps*carry*w+eps*eps*k*theta*d]
    result=solve_ivp(rhs,(0.,1.),np.zeros(2,complex),method="DOP853",rtol=2e-13,atol=2e-15)
    if not result.success:raise RuntimeError(result.message)
    return v*result.y[0,-1]+result.y[1,-1]


def leading_scaled_log_gap(p,q,u):
    """Exponent in sqrt(T) and coefficient of first nonzero log-transform difference."""
    v,k,theta,xi,rho=p
    _,kp,thetap,_,_=q
    if not np.allclose(np.asarray(p)[[0,3,4]],np.asarray(q)[[0,3,4]],rtol=0,atol=1e-12):
        raise ValueError("Common diffusion parameters required")
    a=k*(theta-v)
    if not np.isclose(a,kp*(thetap-v),rtol=0,atol=1e-12):raise ValueError("Matched drift required")
    w=1j*u
    beta=rho*xi
    if beta!=0:
        return 3,-v*(k-kp)*beta*w**3/12
    return 4,-(k-kp)*(a*w*w/12+v*xi*xi*w**4/32)
