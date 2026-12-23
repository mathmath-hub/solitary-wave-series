"""Mid-radius (ball) arithmetic in double precision with rigorous rounding bounds.
Ball(m,r) contains all x with |x-m|<=r. u=2^-53; only the four IEEE 754 operations (round to nearest) are assumed.
For a sum of n complex products the error is at most γ(n)=4(n+4)u times Σ|a||b| (a generous form of the standard bound).
Rounding in the radii themselves is absorbed by the factor UP=1+1e-10 (radii are sums and products of nonnegative numbers, fewer than 1e4 terms per operation).
Underflow is absorbed by adding TINY."""
import numpy as np
from flint import acb,arb,ctx
U=2.0**-53; UP=1+1e-10; TINY=1e-290
gam=lambda n:4*(n+4)*U
class Ball:
    __slots__=('m','r'); __array_priority__=1000
    def __init__(s,m,r=None): s.m=np.asarray(m,complex); s.r=np.zeros(s.m.shape) if r is None else np.asarray(r,float)
    def __getitem__(s,i): return Ball(s.m[i],s.r[i])
    @property
    def shape(s): return s.m.shape
    def ab(s): return (np.abs(s.m)*(1+8*U)+s.r)*UP
    def __neg__(s): return Ball(-s.m,s.r)
    def __add__(s,o):
        o=B(o); m=s.m+o.m; return Ball(m,(s.r+o.r+2*U*np.abs(m))*UP+TINY)
    __radd__=__add__
    def __sub__(s,o): return s+(-B(o))
    def __rsub__(s,o): return B(o)+(-s)
    def __mul__(s,o):
        o=B(o); a,b=np.abs(s.m),np.abs(o.m); return Ball(s.m*o.m,(a*o.r+s.r*b+s.r*o.r+gam(2)*a*b)*UP+TINY)
    __rmul__=__mul__
    def rev(s): return Ball(s.m[:,::-1],s.r[:,::-1])
def B(x): return x if isinstance(x,Ball) else Ball(x)
def cat(L,ax): return Ball(np.concatenate([B(a).m for a in L],ax),np.concatenate([B(a).r for a in L],ax))
def pad(a,k): w=((0,0),(k,k)); return Ball(np.pad(a.m,w),np.pad(a.r,w))
def _cv(a,b):
    n=b.shape[1]; r=np.zeros((a.shape[0],a.shape[1]+n-1),np.result_type(a,b))
    for j in range(n): r[:,j:j+a.shape[1]]+=a*b[:,j:j+1]
    return r
def conv(a,b,M):
    """convolution of two-sided sequences; returns the central part |m|<=M"""
    if a.shape[1]<b.shape[1]: a,b=b,a
    A,Bb=np.abs(a.m),np.abs(b.m); g=gam(b.shape[1]+1)
    m=_cv(a.m,b.m); r=(_cv(A,b.r+g*Bb)+_cv(a.r,Bb+b.r))*UP+TINY
    c=(m.shape[1]-1)//2
    if M<=c: return Ball(m[:,c-M:c+M+1],r[:,c-M:c+M+1])
    return pad(Ball(m,r),M-c)
def dot(A,b):
    """product of A (k,n) and b (n,...); A, b are Balls or arrays"""
    A,b=B(A),B(b); n=A.shape[1]; s=b.shape; bm=b.m.reshape(n,-1); br=b.r.reshape(n,-1); a=np.abs(A.m); ab_=np.abs(bm)
    r=(a@(br+gam(n+1)*ab_)+A.r@(ab_+br))*UP+TINY
    return Ball((A.m@bm).reshape((A.shape[0],)+s[1:]),r.reshape((A.shape[0],)+s[1:]))
def fromacb(rows):
    """2-dimensional list of acb -> Ball; the midpoint is rounded to double and the error put into the radius"""
    m=np.array([[complex(float(x.real.mid()),float(x.imag.mid())) for x in q] for q in rows]); r=np.zeros(m.shape)
    for i,q in enumerate(rows):
        for j,x in enumerate(q): r[i,j]=float(abs(x-acb(m[i,j].real,m[i,j].imag)).upper())*UP+TINY
    return Ball(m,r)
def dft(K):
    """W[k,j]=exp(-2πi jk/K)/K and the roots of unity"""
    z=[acb(0,arb(2*j)/K*arb.pi()).exp() for j in range(K)]
    return fromacb([[z[(-j*k)%K]/K for j in range(K)] for k in range(K)]),fromacb([z])[0]
