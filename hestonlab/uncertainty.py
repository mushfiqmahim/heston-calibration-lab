"""Honest model-set inversion rather than local optimizer witness ranges."""
import numpy as np
from scipy.linalg import cholesky,solve_triangular
from scipy.stats import chi2


def whiten(values,covariance):
    """Whiten row vectors under a known positive-definite covariance."""
    lower=cholesky(np.asarray(covariance,float),lower=True)
    values=np.asarray(values,float)
    shape=values.shape
    return solve_triangular(lower,values.reshape(-1,shape[-1]).T,lower=True).T.reshape(shape)


def residual_confidence(observed,means,covariance,alpha=.05):
    """Invert exact Gaussian residual-norm tests at each model."""
    means=np.asarray(means,float)
    d=whiten(np.asarray(observed)-means,covariance)
    return np.sum(d*d,axis=-1)<=chi2.ppf(1-alpha,means.shape[-1])


def lr_calibration(means,covariance,draws=1999,seed=1):
    """Monte Carlo null statistics for each finite-library likelihood-ratio test."""
    w=whiten(means,covariance)
    rng=np.random.default_rng(seed)
    result=[]
    for i in range(len(w)):
        delta=w-w[i]
        z=rng.standard_normal((draws,w.shape[1]))
        # Under model i, twice log likelihood improvement over i.
        stat=np.max(2*z@delta.T-np.sum(delta**2,axis=1),axis=1)
        result.append(np.sort(stat))
    return np.asarray(result)


def lr_confidence(observed,means,covariance,null_stats,alpha=.05):
    """Rank p-values guarantee marginal finite-library model coverage."""
    w=whiten(means,covariance)
    x=whiten(observed,covariance)
    loss=np.sum((w-x)**2,axis=1)
    stat=loss-loss.min()
    ns=np.asarray(null_stats)
    p=np.array([(1+len(row)-np.searchsorted(row,s,side="left"))/(1+len(row))
                for row,s in zip(ns,stat)])
    return p>alpha


def box_radius(bounds,covariance):
    """Upper bound on Mahalanobis norm for vectors in coordinatewise boxes."""
    b=np.asarray(bounds,float)
    precision=np.linalg.inv(covariance)
    return np.sqrt(np.maximum(0,np.einsum("...i,ij,...j->...",b,np.abs(precision),b)))


def continuous_cell_confidence(observed,anchor_means,price_boxes,covariance,alpha=.05):
    """Outer cover: accept cells whenever their anchor might fit the Gaussian ball.

    The price_boxes must be deterministic *upper* bounds on all coordinatewise
    differences between anchor and any member, including numerical price error.
    """
    means=np.asarray(anchor_means,float)
    distance=np.linalg.norm(whiten(np.asarray(observed)-means,covariance),axis=-1)
    threshold=np.sqrt(chi2.ppf(1-alpha,means.shape[-1]))+box_radius(price_boxes,covariance)
    return distance<=threshold


def directional_box_lower(observed,anchor_means,price_boxes,covariance):
    """Dual-norm lower bound on distance from observations to each quote box."""
    d=np.asarray(observed)-np.asarray(anchor_means)
    b=np.asarray(price_boxes)
    precision=np.linalg.inv(covariance)
    v=d@precision
    norm=np.sqrt(np.maximum(0,np.sum(v*d,axis=-1)))
    margin=np.divide(np.sum(abs(v)*b,axis=-1),norm,out=np.zeros_like(norm),where=norm>0)
    # Also maximize over coordinatewise test directions.
    component=np.max((abs(d)-b)/np.sqrt(np.diag(covariance)),axis=-1)
    return np.maximum(0,np.maximum(norm-margin,component))


def project_interval(mask,lower_targets,upper_targets=None):
    """Smallest interval containing the target values of all accepted cells, or None if none are accepted."""
    lower=np.asarray(lower_targets)
    upper=lower if upper_targets is None else np.asarray(upper_targets)
    return (float(lower[mask].min()),float(upper[mask].max())) if np.any(mask) else None


def drift_entropy_price_bound(anchor,delta_kappa,maturity,strike,rate):
    """Linear matched-drift price modulus under kappa*theta > xi^2.

    All neighbors must share v0, initial variance drift, xi and rho,
    satisfy positive variance and the stipulated strict inverse-moment
    condition, with |delta kappa| bounded by delta_kappa.
    """
    return drift_rectangle_price_bound(anchor,delta_kappa,0.,maturity,strike,rate)


def drift_rectangle_price_bound(anchor,delta_kappa,delta_initial_drift,maturity,strike,rate):
    """Price modulus for joint drift/mean-reversion cells with common diffusion."""
    v,k,theta,xi,rho=np.asarray(anchor,float)
    d=k*theta-xi*xi
    if d<=0 or abs(rho)>=1 or xi<=0:raise ValueError("Strict inverse-moment condition required")
    t=np.asarray(maturity,float)
    strike=np.asarray(strike,float)
    A=max(0.,theta-2*v+v*v*k/d)
    exponential_integral=-np.expm1(-k*t)/k
    integral=A*(t-exponential_integral)
    inverse_integral=k/d*t+(1/v-k/d)*exponential_integral
    tv=np.minimum(1.,(abs(delta_kappa)*np.sqrt(np.maximum(integral,0.))
                   +abs(delta_initial_drift)*np.sqrt(np.maximum(inverse_integral,0.)))/(2*xi*np.sqrt(1-rho*rho)))
    return strike*np.exp(-rate*t)*tv
