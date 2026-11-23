"""Bates-style independent compound-Poisson jumps for model-risk experiments."""
import numpy as np
from .pricing import characteristic,quadrature,variance_swap


def bates_calls(market,strikes,maturities,p,jump_rate,jump_mean,jump_sd,nodes=320,cutoff=360.):
    """European calls in Heston plus independent compensated lognormal jumps."""
    if jump_rate<0 or jump_sd<0:raise ValueError("Nonnegative jump rate and scale required")
    k,t=np.broadcast_arrays(np.asarray(strikes,float),np.asarray(maturities,float))
    shape=k.shape
    k,t=k.ravel()[:,None],t.ravel()[:,None]
    u,w=quadrature(nodes,cutoff)
    compensator=np.expm1(jump_mean+jump_sd**2/2)
    def phi(z):
        jump=np.exp(1j*z*jump_mean-.5*z*z*jump_sd**2)-1-1j*z*compensator
        return characteristic(z,t,p,market)*np.exp(jump_rate*t*jump)
    phase=np.exp(-1j*u*np.log(k/market.spot))/(1j*u)
    p1=.5+np.sum(w*np.real(phase*phi(u-1j)/np.exp((market.rate-market.dividend)*t)),axis=1)/np.pi
    p2=.5+np.sum(w*np.real(phase*phi(u)),axis=1)/np.pi
    return (market.spot*np.exp(-market.dividend*t[:,0])*p1-k[:,0]*np.exp(-market.rate*t[:,0])*p2).reshape(shape)


def log_qv_target(p,jump_rate,jump_mean,jump_sd,maturity=1.):
    """Expected annualized quadratic variation of log price, including jumps."""
    return variance_swap(p,maturity)+jump_rate*(jump_mean**2+jump_sd**2)


def log_contract_target(p,jump_rate,jump_mean,jump_sd,maturity=1.):
    """-2 E[log(S_T/F_T)]/T; differs from log QV with jumps."""
    return variance_swap(p,maturity)+2*jump_rate*(np.expm1(jump_mean+jump_sd**2/2)-jump_mean)
