"""Five-coordinate forward interval automatic differentiation for the Heston transform."""
from mpmath import iv
from .interval_pricing import _cexp,_right_log
COMPLEX_INTERVAL=type(iv.mpc(0))


class Dual:
    """Complex interval value and five complex derivative intervals."""
    __slots__=("value","gradient")
    def __init__(self,value,gradient=None):
        self.value=value if isinstance(value,COMPLEX_INTERVAL) else iv.mpc(value)
        self.gradient=tuple(gradient) if gradient is not None else (iv.mpc(0),)*5
    @staticmethod
    def variable(value,index):
        return Dual(value,tuple(iv.mpc(int(i==index)) for i in range(5)))
    @staticmethod
    def coerce(value):
        return value if isinstance(value,Dual) else Dual(value)
    def __add__(self,other):
        o=self.coerce(other)
        return Dual(self.value+o.value,tuple(a+b for a,b in zip(self.gradient,o.gradient)))
    __radd__=__add__
    def __neg__(self):
        return Dual(-self.value,tuple(-a for a in self.gradient))
    def __sub__(self,other):
        return self+(-self.coerce(other))
    def __rsub__(self,other):
        return self.coerce(other)+(-self)
    def __mul__(self,other):
        o=self.coerce(other)
        return Dual(self.value*o.value,tuple(a*o.value+self.value*b for a,b in zip(self.gradient,o.gradient)))
    __rmul__=__mul__
    def __truediv__(self,other):
        o=self.coerce(other)
        value=self.value/o.value
        return Dual(value,tuple((a-value*b)/o.value for a,b in zip(self.gradient,o.gradient)))
    def __rtruediv__(self,other):
        return self.coerce(other)/self
    def exp(self):
        y=_cexp(self.value)
        return Dual(y,tuple(y*a for a in self.gradient))
    def right_log(self):
        y=_right_log(self.value)
        return Dual(y,tuple(a/self.value for a in self.gradient))
    def right_sqrt(self):
        x=self.value
        if not x.real.a>0:raise ArithmeticError("Discriminant interval is not in right half-plane")
        dr=iv.sqrt((iv.sqrt(x.real**2+x.imag**2)+x.real)/2)
        y=iv.mpc(dr,x.imag/(2*dr))
        return Dual(y,tuple(a/(2*y) for a in self.gradient))


def half_shift_gradient(u,p,t,carry,log_spot_strike):
    """Enclose integrand and its parameter gradient over a rectangular box.

    The discriminant value uses an algebraically positive real expression;
    derivatives use the equivalent original complex polynomial.
    """
    v,k,theta,xi,rho=[Dual.variable(x,i) for i,x in enumerate(p)]
    w=iv.mpc(iv.mpf(1)/2,u)
    a=k-rho*xi*w
    b=a*a+xi*xi*(u*u+iv.mpf(1)/4)
    ar=k.value.real-rho.value.real*xi.value.real/2
    ai=-rho.value.real*xi.value.real*u
    positive_re=ar**2+xi.value.real**2*((1-rho.value.real**2)*u*u+iv.mpf(1)/4)
    b=Dual(iv.mpc(positive_re,2*ar*ai),b.gradient)
    d=b.right_sqrt()
    g=(a-d)/(a+d);e=(d*(-t)).exp()
    l=(1-g*e).right_log()-(1-g).right_log()
    C=k*theta/(xi*xi)*((a-d)*t-l*2)
    D=(a-d)/(xi*xi)*(1-e)/(1-g*e)
    psi=(C+D*v+w*(carry*t+log_spot_strike)).exp()
    denom=u*u+iv.mpf(1)/4
    return psi.value.real/denom,tuple(a.real/denom for a in psi.gradient)
