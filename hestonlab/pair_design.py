"""Finite-model target-separation design using a mixed-integer linear program."""
import numpy as np
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.special import ndtr,ndtri,log_ndtr


def pair_information(prices,targets,noise,min_gap):
    """Rows are squared Mahalanobis contributions of target-separated model pairs."""
    prices=np.asarray(prices,float)
    targets=np.asarray(targets,float)
    i,j=np.triu_indices(len(targets),k=1)
    gap=np.abs(targets[i]-targets[j])
    keep=gap>=min_gap
    i,j,gap=i[keep],j[keep],gap[keep]
    return ((prices[i]-prices[j])/np.asarray(noise))**2,gap


def worst_two_point_risk(info,gaps,selected):
    """Largest Gaussian two-point testing risk over candidate model pairs for a chosen quote set."""
    squared=np.sum(info[:,np.asarray(selected,int)],axis=1)
    return float(np.max(gaps*ndtr(-np.sqrt(squared)/2)))


def maximin_design(info,budget,time_limit=30.,coverage=None):
    """Maximize the minimum pair separation; return a feasible incumbent and gap."""
    info=np.asarray(info,float)
    n_pairs,n_quotes=info.shape
    if not n_pairs or not 0<budget<=n_quotes:raise ValueError("Invalid design problem")
    # Scale to avoid huge constraint coefficients from deep-in-the-money contrasts.
    scale=max(float(np.median(np.max(info,axis=1))),1.)
    a=np.column_stack([info/scale,-np.ones(n_pairs)])
    budget_row=np.r_[np.ones(n_quotes),0.]
    cons=[LinearConstraint(a,0,np.inf),LinearConstraint(budget_row,budget,budget)]
    for indices,minimum in (coverage or []):
        row=np.zeros(n_quotes+1);row[np.asarray(indices,int)]=1
        cons.append(LinearConstraint(row,minimum,np.inf))
    result=milp(np.r_[np.zeros(n_quotes),-1.],
                integrality=np.r_[np.ones(n_quotes),0],
                bounds=Bounds(np.zeros(n_quotes+1),np.r_[np.ones(n_quotes),np.inf]),
                constraints=cons,options={"time_limit":time_limit,"mip_rel_gap":.001})
    if result.x is None:raise RuntimeError("No feasible design returned: "+result.message)
    selected=np.flatnonzero(result.x[:-1]>.5)
    if len(selected)!=budget:raise RuntimeError("Invalid integer budget")
    if any(len(set(selected)&set(indices))<minimum for indices,minimum in (coverage or [])):
        raise RuntimeError("Coverage constraints not met")
    minimum=float(np.min(info[:,selected].sum(axis=1)))
    return selected,dict(status=int(result.status),message=result.message,
                         minimum_pair_information=minimum,
                         relative_mip_gap=float(result.mip_gap),
                         optimizer_upper_bound=float(-result.mip_dual_bound*scale))


def minimax_pair_risk_design(info,gaps,budget,initial=None,iterations=26,time_limit=10.):
    """Minimize worst exact two-hypothesis risk over finite pairs by MILP feasibility.

    Returns a feasible design and a certified optimization bracket to solver
    tolerance. This is not an upper bound on the risk of the whole model library.
    """
    info=np.asarray(info,float)
    gaps=np.asarray(gaps,float)
    n_pairs,n_quotes=info.shape
    if not n_pairs or not 0<budget<=n_quotes or np.any(gaps<=0):
        raise ValueError("Invalid finite-pair design")
    if initial is None:initial=maximin_design(info,budget)[0]
    incumbent=np.asarray(initial,int)
    def log_risk(ids):
        return float(np.max(np.log(gaps)+log_ndtr(-np.sqrt(info[:,ids].sum(axis=1))/2)))
    # Each pair cannot collect more than its own budget largest contributions.
    individual_best=np.sort(info,axis=1)[:,-budget:].sum(axis=1)
    lower=float(np.max(np.log(gaps)+log_ndtr(-np.sqrt(individual_best)/2)))
    upper=log_risk(incumbent)
    completed=0
    for _ in range(iterations):
        if upper-lower<1e-4:break
        mid=(lower+upper)/2
        ratio=np.exp(mid-np.log(gaps))
        active=ratio<.5
        required=4*ndtri(ratio[active])**2
        if np.any(~np.isfinite(required)):
            raise RuntimeError("Risk target below floating-point support")
        result=milp(np.zeros(n_quotes),integrality=np.ones(n_quotes),
                    bounds=Bounds(np.zeros(n_quotes),np.ones(n_quotes)),
                    constraints=[LinearConstraint(info[active],required,np.inf),
                                  LinearConstraint(np.ones(n_quotes),budget,budget)],
                    options={"time_limit":time_limit})
        if result.x is not None:
            candidate=np.flatnonzero(result.x>.5)
            if len(candidate)!=budget:raise RuntimeError("Invalid incumbent")
            achieved=log_risk(candidate)
            if achieved>mid+1e-6:raise RuntimeError("Feasibility tolerance not met")
            if achieved<upper:
                incumbent=candidate;upper=achieved
            else:break
        elif result.status==2:
            lower=mid
        else:
            break  # undecided time limit: do not pretend infeasibility
        completed+=1
    return incumbent,dict(log_risk_lower=lower,log_risk_upper=upper,
                         risk_lower=float(np.exp(lower)),risk_upper=float(np.exp(upper)),
                         iterations=completed,relative_bracket=float(np.expm1(upper-lower)))
