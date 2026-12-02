"""Bounded least squares and local identifiability in scaled coordinates."""
import numpy as np
from scipy.optimize import least_squares
from .pricing import LOW, HIGH, heston_calls

SPAN = HIGH-LOW


def decode(x):
    """Map scaled coordinates in [0, 1] to Heston parameters (v0, kappa, theta, xi, rho)."""
    return LOW+SPAN*np.asarray(x)


def encode(p):
    """Map Heston parameters (v0, kappa, theta, xi, rho) to scaled coordinates in [0, 1]."""
    return (np.asarray(p)-LOW)/SPAN


def fit(market, k, t, prices, noise, starts, indices=None, nodes=None, cutoff=None):
    """Fit Heston parameters to call prices by noise-weighted least squares, keeping the best of several starts."""
    indices = np.arange(len(k)) if indices is None else np.asarray(indices)
    k, t, prices, noise = [np.asarray(a)[indices] for a in (k,t,prices,noise)]
    def residual(x):
        return (heston_calls(market,k,t,decode(x),nodes,cutoff)-prices)/noise
    solutions = [least_squares(residual, np.clip(x, 1e-6, 1-1e-6),
                               bounds=(0.,1.), max_nfev=180,
                               ftol=1e-9, xtol=1e-9, gtol=1e-9)
                 for x in starts]
    return min(solutions, key=lambda s: np.dot(s.fun,s.fun))


def jacobian(fun, x, step=1e-4):
    """Central-difference Jacobian of fun at scaled point x, clipped to the unit box."""
    x = np.asarray(x,float)
    columns = []
    for i in range(len(x)):
        lo, hi = x.copy(), x.copy()
        lo[i] = max(0.,x[i]-step)
        hi[i] = min(1.,x[i]+step)
        columns.append((fun(hi)-fun(lo))/(hi[i]-lo[i]))
    return np.stack(columns, axis=-1)


def information(j, indices, ridge=1e-5):
    """Ridge-regularized information matrix J'J for the selected quote rows."""
    j = j[np.asarray(indices,dtype=int)]
    return j.T@j+ridge*np.eye(j.shape[1])


def select(j, initial, count, method, rng, target=None, ridge=1e-5):
    """Greedy D-optimal or c-optimal selection with equal per-quote costs."""
    selected = list(initial)
    remaining = set(range(len(j)))-set(selected)
    for _ in range(count):
        candidates = np.array(sorted(remaining))
        if method == "random":
            winner = int(rng.choice(candidates))
        else:
            cov = np.linalg.inv(information(j,selected,ridge))
            rows = j[candidates]
            denominator = 1+np.einsum("ij,jk,ik->i",rows,cov,rows)
            if method == "d-optimal":
                scores = np.log(denominator)
            elif method == "c-optimal":
                scores = (rows@cov@target)**2/denominator
            else:
                raise ValueError(method)
            winner = int(candidates[np.argmax(scores)])
        selected.append(winner)
        remaining.remove(winner)
    return np.array(selected)


def ensemble_select(designs, initial, count, ridge=1e-5):
    """Greedy mean fractional target-variance reduction across pilot scenarios."""
    selected=list(initial)
    remaining=set(range(len(designs[0][0])))-set(selected)
    for _ in range(count):
        candidates=np.array(sorted(remaining))
        score=np.zeros(len(candidates))
        for j,g in designs:
            cov=np.linalg.inv(information(j,selected,ridge))
            a=j[candidates]
            denom=1+np.einsum("ij,jk,ik->i",a,cov,a)
            variance=max(float(g@cov@g),1e-12)
            score += (a@cov@g)**2/(denom*variance)
        winner=int(candidates[np.argmax(score)])
        selected.append(winner);remaining.remove(winner)
    return np.array(selected)
