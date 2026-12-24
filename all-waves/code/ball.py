"""Midpoint-radius interval arithmetic on double precision arrays. B(m,r) means: the true value x satisfies |x-m|<=r. m is real or complex, r>=0.
Only the IEEE 754 operations + - * / and sqrt (rounding to nearest, relative error u=2^-53) are used. Elementary functions are enclosed entry by entry with Arb.
The radius of a matrix product uses the bound |fl(AB)-AB| <= γ|A||B|, valid for any order of summation and with or without fused multiply-add (Rump's method; it assumes a BLAS that does not use Strassen-type algorithms).
Rounding in the computation of the radii is covered by a final factor (1+margin). Underflow is absorbed by adding TINY.
Comparisons: a<b, a>b mean "certainly", a<=b, a>=b mean "possibly"."""
import numpy as np
from flint import arb,acb,ctx
ctx.prec=100; U=2.**-53; TINY=1e-290
def _cx(x): return np.iscomplexobj(x)
class B:
    __array_priority__=1000; __array_ufunc__=None; __slots__=('m','r')
    def __init__(s,m,r=0.): s.m=np.asarray(m,dtype=complex if _cx(m) else float); s.r=np.broadcast_to(np.asarray(r,float),s.m.shape)
    @property
    def shape(s): return s.m.shape
    @property
    def ndim(s): return s.m.ndim
    @property
    def T(s): return B(s.m.T,s.r.T)
    @property
    def real(s): return B(s.m.real,s.r)
    @property
    def imag(s): return B(s.m.imag,s.r)
    def __len__(s): return len(s.m)
    def __iter__(s): return (s[i] for i in range(len(s)))
    def __getitem__(s,k): return B(s.m[k],s.r[k])
    def reshape(s,*a): return B(s.m.reshape(*a),s.r.reshape(*a))
    def conj(s): return B(s.m.conj(),s.r)
    def amag(s): return np.abs(s.m)*(1+4*U)                                   # upper bound of |m|
    def hi(s): return s.amag()*(1+4*U)+s.r*(1+4*U)+TINY if _cx(s.m) else _up(s.m+s.r)
    def lo(s): return np.abs(s.m)*(1-6*U)-s.r*(1+4*U)-TINY if _cx(s.m) else _dn(s.m-s.r)   # for complex numbers a lower bound of the modulus
    def __neg__(s): return B(-s.m,s.r)
    def __abs__(s): return B(np.abs(s.m),(s.r+3*U*np.abs(s.m))*(1+8*U)+TINY) if _cx(s.m) else B(np.abs(s.m),s.r)
    def __add__(s,o):
        o=v(o); m=s.m+o.m; return B(m,(s.r+o.r+2*U*np.abs(m))*(1+8*U))
    __radd__=__add__
    def __sub__(s,o): return s+(-v(o))
    def __rsub__(s,o): return v(o)+(-s)
    def __mul__(s,o):
        o=v(o); m=s.m*o.m; a,b=np.abs(s.m),np.abs(o.m); g=(6 if _cx(s.m) and _cx(o.m) else 2)*U
        return B(m,(a*o.r+s.r*b+s.r*o.r+g*a*b)*(1+16*U)+TINY)
    __rmul__=__mul__
    def inv(s):
        if _cx(s.m): d=s.m.real**2+s.m.imag**2; m=s.m.conj()/d
        else: m=1/s.m
        a=np.abs(s.m)*(1-4*U); l=(a-s.r)*(1-4*U); assert (l>0).all(),'division by a number containing 0'
        return B(m,(s.r/(a*l)+12*U/a)*(1+16*U)+TINY)
    def __truediv__(s,o): return s*v(o).inv()
    def __rtruediv__(s,o): return v(o)*s.inv()
    def __pow__(s,k):
        assert isinstance(k,int) and k>0; p=s
        for _ in range(k-1): p=p*s
        return p
    def __matmul__(s,o): return mm(s,v(o))
    def __rmatmul__(s,o): return mm(v(o),s)
    def sum(s,ax=None):
        n=s.m.size if ax is None else s.m.shape[ax]; g=3*(n+2)*U
        return B(s.m.sum(ax),((s.r+g*np.abs(s.m)).sum(ax))*(1+2*(n+8)*U)+TINY)
    def cumsum(s,ax=0):
        n=s.m.shape[ax]; g=3*(n+2)*U; return B(np.cumsum(s.m,ax),np.cumsum(s.r+g*np.abs(s.m),ax)*(1+2*(n+8)*U)+TINY)
    def max(s,ax=None): return B(s.hi().max(ax))                               # upper bound
    def min(s,ax=None): return B(s.lo().min(ax))                               # lower bound
    def all(s): raise TypeError
    def copy(s): return B(s.m.copy(),s.r.copy())
    def __lt__(s,o): return s.hi()<v(o).lo() if not _cx(s.m) else NotImplemented
    def __gt__(s,o): return s.lo()>v(o).hi() if not _cx(s.m) else NotImplemented
    def __le__(s,o): return ~(s>v(o))
    def __ge__(s,o): return ~(s<v(o))
    def __float__(s): return float(s.hi())
    def __format__(s,f): return format(float(s),f)
def _up(x): return np.nextafter(x,np.inf)
def _dn(x): return np.nextafter(x,-np.inf)
def v(x): return x if isinstance(x,B) else B(x)
def mm(a,b):
    vec=b.ndim==1; n=a.shape[-1]; g=5*(n+4)*U; am,bm=np.abs(a.m),np.abs(b.m); R=am@(b.r+g*bm)
    if a.r.any(): R=R+a.r@(bm+b.r)
    m=(a.m.real@b.m+1j*(a.m.imag@b.m)) if _cx(a.m) and not _cx(b.m) else (a.m@b.m.real+1j*(a.m@b.m.imag)) if _cx(b.m) and not _cx(a.m) else a.m@b.m
    return B(m,R*(1+4*(n+8)*U)+TINY)
# ---- conversion from and to Arb
def fa(x):                                                                      # (sequence of) Arb numbers -> B
    a=np.empty(len(x),object); a[:]=x; cx=isinstance(x[0],acb)
    if cx: m=np.array([complex(float(z.real.mid()),float(z.imag.mid())) for z in x]); r=np.array([float((z-acb(c.real,c.imag)).abs_upper()) for z,c in zip(x,m)])
    else: m=np.array([float(z.mid()) for z in x]); r=np.array([float((z-arb(c)).abs_upper()) for z,c in zip(x,m)])
    return B(m,r*(1+4*U)+TINY*(r>0))
def ta(b):                                                                      # B (one-dimensional) -> list of Arb numbers
    if _cx(b.m): return [acb(arb(z.real,r),arb(z.imag,r)) for z,r in zip(b.m.ravel().tolist(),b.r.ravel().tolist())]
    return [arb(z,r) for z,r in zip(b.m.ravel().tolist(),b.r.ravel().tolist())]
def fn(f):
    def g(x):
        x=v(x); y=fa([f(z) for z in ta(x)]); return y.reshape(x.shape)
    return g
exp,sin,cos,sinh,cosh,tan,sqrt,asinh,log=[fn(f) for f in (lambda z:z.exp(),lambda z:z.sin(),lambda z:z.cos(),lambda z:z.sinh(),lambda z:z.cosh(),lambda z:z.tan(),lambda z:z.sqrt(),lambda z:z.asinh(),lambda z:z.log())]
expm1=fn(lambda z:z.expm1() if hasattr(z,'expm1') else z.exp()-1)
PI=fa([arb.pi()])[0]
def cat(l): l=[v(x) for x in l]; l=[x.reshape(-1) if x.ndim==0 else x for x in l]; return B(np.concatenate([x.m for x in l]),np.concatenate([x.r for x in l]))
def stack(l): return B(np.array([x.m for x in l]),np.array([x.r for x in l]))
def diag(b): return B(np.diag(b.m),np.diag(b.r))
def up(b): return b.hi() if isinstance(b,B) else np.asarray(b,float)           # array of upper bounds
# ---- vectorised exp, sin, cosh (Taylor expansion with + - * / only; the truncation error is added to the radius)
_LN2=fa([arb(2).log()])[0]; _FC=[fa([1/arb(k).fac()])[0] for k in range(26)]
def _hor(x,cf):
    y=B(np.full(x.shape,cf[-1].m),np.full(x.shape,cf[-1].r))
    for t in cf[-2::-1]: y=y*x+t
    return y
def vexp(x):
    x=v(x); k=np.rint(x.m/float(_LN2.m)); t=x-B(k)*_LN2; assert (np.abs(t.m)+t.r).max()<.5; y=_hor(t,_FC[:19]); y=B(y.m,y.r+1e-22)       # .5^19/19!·2<4e-23
    s=np.ldexp(1.,k.astype(int)); return B(y.m*s,y.r*s+TINY)
def vsin(x):
    x=v(x); assert (np.abs(x.m)+x.r).max()<1.2; q=x*x; return x*_vs(_hor(q,[_FC[2*k+1]*(-1.)**k for k in range(11)]),4e-21)          # 1.2^22/23!
def _vs(y,e): return B(y.m,y.r+e)
