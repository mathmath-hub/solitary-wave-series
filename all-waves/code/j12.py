"""First and second integrals of the kernel K=(1/π)ln coth(|r|/2). Enclosed with Arb and rounded to double precision (error about 1e-15)."""
import numpy as np
from flint import arb,acb,ctx
ctx.prec=90; PI=arb.pi(); Z3=arb(3).zeta(); _m={}
def _L(s,q): return acb(q).polylog(s).real
def _j(x):
    if x in _m: return _m[x]
    if x<=0: r=(0.,0.)
    else:
        q=(-arb(x)).exp(); c=2/PI; r=(float((c*(PI**2/8-(_L(2,q)-_L(2,q*q)/4))).mid()),float((c*(arb(x)*PI**2/8-Z3*7/8+_L(3,q)-_L(3,q*q)/8)).mid()))
    _m[x]=r; return r
def J1(v): v=np.atleast_1d(np.asarray(v,float)); return np.array([_j(float(x))[0] for x in v.ravel()]).reshape(v.shape)
def J2(v): v=np.atleast_1d(np.asarray(v,float)); return np.array([_j(float(x))[1] for x in v.ravel()]).reshape(v.shape)
