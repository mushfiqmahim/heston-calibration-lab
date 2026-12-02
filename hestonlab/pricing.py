"""Risk-neutral Heston prices with constant interest and dividend rates."""
from dataclasses import dataclass
from functools import lru_cache
import numpy as np
from scipy.special import ndtr
from scipy.optimize import brentq


@dataclass(frozen=True)
class Market:
    """Spot price and continuously compounded interest and dividend rates."""
    spot: float = 100.0
    rate: float = 0.03
    dividend: float = 0.0


# Parameter order throughout the project: v0, kappa, theta, xi, rho.
LOW = np.array([0.005, 0.1, 0.005, 0.05, -0.95])
HIGH = np.array([0.20, 8.0, 0.20, 1.2, 0.8])
DEFAULT_NODES, DEFAULT_CUTOFF = 160, 180.0
SHORT_MATURITY = 0.1  # below this, default quadrature is widened


def bs_call(market, strike, maturity, sigma):
    """Black-Scholes price of a European call."""
    s, r, q = market.spot, market.rate, market.dividend
    k, t = np.asarray(strike), np.asarray(maturity)
    d1 = (np.log(s/k) + (r-q+sigma*sigma/2)*t)/(sigma*np.sqrt(t))
    d2 = d1-sigma*np.sqrt(t)
    return s*np.exp(-q*t)*ndtr(d1)-k*np.exp(-r*t)*ndtr(d2)


def implied_vol(market, strike, maturity, price):
    """Black-Scholes implied volatility of a call price, or NaN outside no-arbitrage bounds."""
    intrinsic = max(market.spot*np.exp(-market.dividend*maturity)
                    -strike*np.exp(-market.rate*maturity), 0)
    upper = market.spot*np.exp(-market.dividend*maturity)
    if not intrinsic < price < upper:
        return np.nan
    return brentq(lambda vol: bs_call(market, strike, maturity, vol)-price,
                  1e-6, 8.0)


@lru_cache(maxsize=16)
def quadrature(nodes, cutoff):
    """Gauss-Legendre nodes and weights on [0, cutoff]."""
    x, w = np.polynomial.legendre.leggauss(nodes)
    return (x+1)*cutoff/2, w*cutoff/2


def characteristic(u, t, p, market):
    """Characteristic function of log(S_T/S_0), stable little-trap form."""
    v0, kappa, theta, xi, rho = p
    if xi == 0:
        iv = theta*t + (v0-theta)*(-np.expm1(-kappa*t))/kappa
        return np.exp(1j*u*((market.rate-market.dividend)*t-iv/2)-u*u*iv/2)
    a = kappa - rho*xi*1j*u
    d = np.sqrt(a*a + xi*xi*(u*u+1j*u))
    d = np.where(np.real(d)<0, -d, d)
    g = (a-d)/(a+d)
    e = np.exp(-d*t)
    c = kappa*theta/xi**2*((a-d)*t-2*np.log((1-g*e)/(1-g)))
    b = (a-d)/xi**2*(1-e)/(1-g*e)
    return np.exp(1j*u*(market.rate-market.dividend)*t+c+b*v0)


def heston_calls(market, strikes, maturities, p, nodes=None, cutoff=None):
    """Vectorized Heston European call prices.

    When nodes and cutoff are not given, the quadrature uses 160 nodes and
    cutoff 180 for maturities of 0.1 years or longer (the setting behind all
    published results) and widens both by sqrt(0.1 / shortest maturity) for
    shorter maturities, where the integrand decays more slowly. Explicit
    nodes and cutoff are always used as given; check results by refining both.
    """
    k, t = np.broadcast_arrays(np.asarray(strikes, float), np.asarray(maturities, float))
    shape = k.shape
    k, t = k.ravel()[:,None], t.ravel()[:,None]
    if np.any(k<=0) or np.any(t<=0) or market.spot<=0:
        raise ValueError("spot, strikes, maturities must be positive")
    if nodes is None or cutoff is None:
        scale = max(1.0, np.sqrt(SHORT_MATURITY/t.min()))
        nodes = int(np.ceil(DEFAULT_NODES*scale)) if nodes is None else nodes
        cutoff = DEFAULT_CUTOFF*scale if cutoff is None else cutoff
    u, w = quadrature(nodes, cutoff)
    phase = np.exp(-1j*u*np.log(k/market.spot))/(1j*u)
    phi2 = characteristic(u, t, p, market)
    phi1 = characteristic(u-1j, t, p, market)/np.exp((market.rate-market.dividend)*t)
    probs = [0.5+np.sum(w*np.real(phase*phi),axis=1)/np.pi for phi in (phi1,phi2)]
    return (market.spot*np.exp(-market.dividend*t[:,0])*probs[0]
            -k[:,0]*np.exp(-market.rate*t[:,0])*probs[1]).reshape(shape)


def path_statistics(market, p, z1, z2, maturity=1., monitor_every=1):
    """Terminal, arithmetic-average and minimum prices under full truncation."""
    if z1.shape != z2.shape or z1.ndim != 2 or z1.shape[1] == 0:
        raise ValueError("normal arrays must have equal nonempty (paths, steps) shapes")
    v0, kappa, theta, xi, rho = p
    n, steps = z1.shape
    if monitor_every<=0 or steps%monitor_every:
        raise ValueError("monitor_every must divide the number of simulation steps")
    dt = maturity/steps
    v = np.full(n, v0)
    log_s = np.full(n, np.log(market.spot))
    total = np.zeros(n)
    minimum = np.full(n, market.spot)
    for j in range(steps):
        vp = np.maximum(v, 0.)
        root = np.sqrt(vp*dt)
        log_s += (market.rate-market.dividend-vp/2)*dt + root*z1[:,j]
        v += kappa*(theta-vp)*dt + xi*root*(rho*z1[:,j]+np.sqrt(1-rho*rho)*z2[:,j])
        spot = np.exp(log_s)
        if (j+1)%monitor_every==0:
            total += spot
            minimum = np.minimum(minimum, spot)
    return spot, total/(steps//monitor_every), minimum


def asian_payoffs(market, p, z1, z2, maturity=1., strike=100., monitor_every=1):
    """Discounted arithmetic Asian call, discrete monitoring, full-truncation Euler."""
    _, average, _ = path_statistics(market,p,z1,z2,maturity,monitor_every)
    return np.exp(-market.rate*maturity)*np.maximum(average-strike, 0.)


def barrier_payoffs(market, p, z1, z2, maturity=1., strike=100., barrier=85., monitor_every=1):
    """Discretely monitored down-and-out put, including initial observation."""
    terminal, _, minimum = path_statistics(market,p,z1,z2,maturity,monitor_every)
    return np.exp(-market.rate*maturity)*np.maximum(strike-terminal,0.)*(minimum>barrier)


def variance_swap(p, maturity=1.):
    """Fair variance-swap strike (expected average variance) under Heston parameters p."""
    v0, kappa, theta, _, _ = p
    return theta+(v0-theta)*(-np.expm1(-kappa*maturity))/(kappa*maturity)
