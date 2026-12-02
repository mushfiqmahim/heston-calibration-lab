"""Outward interval arithmetic for the half-shift Fourier call-price enclosure.

Uses mpmath.iv's experimental interval backend. Certification is conditional
on correct enclosure by that backend; no claim of independently audited
arithmetic primitives. Inputs are treated as the exact supplied decimal strings.
"""
from math import comb,factorial
from time import perf_counter
from mpmath import iv
import numpy as np


def real(x):
    """Convert a number or a (low, high) pair to an mpmath interval."""
    if isinstance(x,(tuple,list)):
        if len(x)!=2:raise ValueError("Interval inputs require two endpoints")
        return iv.mpf([str(x[0]),str(x[1])])
    return iv.mpf(str(x))


def _cexp(z):
    mag=iv.exp(z.real)
    return iv.mpc(mag*iv.cos(z.imag),mag*iv.sin(z.imag))


def _right_log(z):
    if not z.real.a>0:
        raise ArithmeticError("Right-half-plane log branch could not be enclosed")
    return iv.mpc(iv.ln(z.real*z.real+z.imag*z.imag)/2,
                  iv.atan2(z.imag,z.real))


def _half_shift_integrand(u,p,t,carry,log_spot_strike):
    v,k,theta,xi,rho=p
    # w=1/2+iu; discriminant has strictly positive real part on this contour.
    ar=k-rho*xi/2
    ai=-rho*xi*u
    re=ar*ar+xi*xi*((1-rho*rho)*u*u+iv.mpf(1)/4)
    im=2*ar*ai
    dr=iv.sqrt((iv.sqrt(re*re+im*im)+re)/2)
    di=im/(2*dr)
    d=iv.mpc(dr,di)
    a=iv.mpc(ar,ai)
    g=(a-d)/(a+d)
    e=_cexp(-d*t)
    # |g|<1 follows from ar>0 and Re(a conj(d))>0. Both log arguments
    # lie in the right half-plane, so separate logs select a continuous branch.
    l=_right_log(1-g*e)-_right_log(1-g)
    C=k*theta/(xi*xi)*((a-d)*t-2*l)
    D=(a-d)/(xi*xi)*(1-e)/(1-g*e)
    w=iv.mpc(iv.mpf(1)/2,u)
    psi=_cexp(w*(carry*t+log_spot_strike)+C+D*v)
    return psi.real/(u*u+iv.mpf(1)/4)


def _tail_bound(p,t,r,q,s,k,U):
    v,kap,theta,xi,rho=p
    lam=(1-rho*rho)*U*U
    d=iv.sqrt(kap*kap+2*xi*xi*lam)
    e=iv.exp(-d*t)
    den=d+kap+(d-kap)*e
    B=-2*lam*(1-e)/den
    A=2*kap*theta/(xi*xi)*(iv.ln(2*d/den)+(kap-d)*t/2)
    F=s*iv.exp((r-q)*t)
    return iv.exp(-r*t)*iv.sqrt(F*k)*iv.exp((A+B*v)/2)/(iv.pi*U)


def _endpoints(x):
    # Binary64 export is widened by one representable unit in each direction.
    return (float(np.nextafter(float(x.a),-np.inf)),
            float(np.nextafter(float(x.b),np.inf)))


def interval_call(market,strike,t,p,tolerance=1e-5,dps=35,centered=False):
    """Return interval price, including all interval nodal and analytic error terms.

    Each Heston parameter may be a decimal point or interval [lo,hi].
    Bounds must lie in xi,kappa,theta,v0>0, |rho|<1, and
    kappa-rho*xi/2>0 to establish the half-shift branch analytically.
    Failure to enclose a branch safely raises rather than returns a price.
    """
    old=iv.dps
    iv.dps=dps
    start=perf_counter()
    try:
        v,kap,theta,xi,rho=map(real,p)
        pars=(v,kap,theta,xi,rho)
        S,K,T,r,q,tol=map(real,[market.spot,strike,t,market.rate,market.dividend,tolerance])
        if not (v.a>0 and kap.a>0 and theta.a>0 and xi.a>0 and
                rho.a>-1 and rho.b<1 and (kap-rho*xi/2).a>0 and
                S.a>0 and K.a>0 and T.a>0 and tol.a>0):
            raise ValueError("Unsupported parameters or half-shift log branch")
        cutoff=16
        tail=_tail_bound(pars,T,r,q,S,K,iv.mpf(cutoff))
        while not tail.b<=(tol/2).a:
            cutoff*=2
            if cutoff>65536:raise ArithmeticError("Fourier cutoff too large")
            tail=_tail_bound(pars,T,r,q,S,K,iv.mpf(cutoff))
        F=S*iv.exp((r-q)*T)
        scale=K*iv.exp(-r*T)/iv.pi
        moments=[iv.sqrt(F/K)]+[(2*j/iv.e)**j*(1+F/K) for j in range(1,5)]
        coeff=[comb(4,j)*moments[4-j]*factorial(j+1) for j in range(5)]
        def fourth(u):
            base=u*u+iv.mpf(1)/4
            return sum(coeff[j]/iv.sqrt(base)**(j+2) for j in range(5))
        carry=r-q
        logsk=iv.ln(S/K)
        # Approximate float mesh generation only. Actual binary nodes are exact
        # interval inputs; every panel error is recomputed using interval math.
        cf=np.array([float(c.b) for c in coeff])
        powers=np.arange(2,7)/2
        s_float=float(scale.b);tol_float=float(tol.a)
        integral=iv.mpf(0);error=iv.mpf(0);u=0.;panels=0
        if centered:
            from decimal import Decimal,localcontext
            from .interval_ad import half_shift_gradient
            with localcontext() as context:
                context.prec=2*dps
                center_decimals=[(Decimal(str(x[0]))+Decimal(str(x[1])))/2
                                 if isinstance(x,(tuple,list)) else Decimal(str(x)) for x in p]
                midpoint=list(map(real,center_decimals))
            if any(y.a<x.a or y.b>x.b for x,y in zip(pars,midpoint)):
                raise ArithmeticError("Rounded midpoint cannot be enclosed in parameter box")
            gradient=[iv.mpf(0) for _ in range(5)]
            center_sum=iv.mpf(0)
            def node(u):
                val,grad=half_shift_gradient(u,pars,T,carry,logsk)
                center=_half_shift_integrand(u,midpoint,T,carry,logsk)
                return val,grad,center
        else:
            def node(u):return _half_shift_integrand(u,pars,T,carry,logsk)
        left=node(iv.mpf(u))
        while u<cutoff:
            guess=float(np.sum(cf/(u*u+.25)**powers))
            step=min(1.,cutoff-u,(2880*tol_float/(2*s_float*guess*(u+2)**2))**.25)
            end=min(float(cutoff),u+step)
            if end<=u:raise ArithmeticError("Mesh underflow")
            l,h=iv.mpf(u),iv.mpf(end)
            width=h-l
            mid=node((l+h)/2)
            right=node(h)
            if centered:
                integral+=width*(left[0]+4*mid[0]+right[0])/6
                center_sum+=width*(left[2]+4*mid[2]+right[2])/6
                for i in range(5):
                    gradient[i]+=width*(left[1][i]+4*mid[1][i]+right[1][i])/6
            else:
                integral+=width*(left+4*mid+right)/6
            error+=scale*width**5*fourth(l)/2880
            left=right;u=end;panels+=1
        numerical=S*iv.exp(-q*T)-scale*integral
        direct=numerical
        if centered:
            center_price=S*iv.exp(-q*T)-scale*center_sum
            grad_price=[-scale*x for x in gradient]
            mean_value=center_price+sum(g*(x-y) for g,x,y in zip(grad_price,pars,midpoint))
            low=max(direct.a,mean_value.a);high=min(direct.b,mean_value.b)
            if low>high:raise ArithmeticError("Independent interval forms do not intersect")
            numerical=iv.mpf([low,high])
        total=error+tail
        enclosure=numerical+iv.mpf([-total.b,total.b])
        lo,hi=_endpoints(enclosure)
        nlo,nhi=_endpoints(numerical)
        if not total.b<=tol.a:raise ArithmeticError("Recomputed analytic budget exceeds requested tolerance")
        result=dict(lower=lo,upper=hi,width=hi-lo,interval_nodal_lower=nlo,
                    interval_nodal_upper=nhi,cutoff=cutoff,panels=panels,
                    analytic_error_upper=_endpoints(total)[1],decimal_precision=dps,
                    wall_seconds=perf_counter()-start)
        if centered:
            dlo,dhi=_endpoints(direct+iv.mpf([-total.b,total.b]))
            mlo,mhi=_endpoints(mean_value+iv.mpf([-total.b,total.b]))
            result.update(direct_width=dhi-dlo,mean_value_width=mhi-mlo,
                          center_quadrature_interval=_endpoints(center_price),
                          center_parameters=list(map(str,center_decimals)),
                          quadrature_gradient_intervals=[_endpoints(x) for x in grad_price])
        return result
    finally:
        iv.dps=old
