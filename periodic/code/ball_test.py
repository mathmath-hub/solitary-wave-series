"""Test of ball.py: random balls, +, *, conv, dot; the value computed with 40 digits at points of the balls must lie in the result. A check, not a proof."""
import numpy as np; from ball import *; ctx.dps=40; rg=np.random.default_rng(1); bad=n=0; tight=0
R=lambda s:(rg.normal(size=s)+1j*rg.normal(size=s))*10.**rg.uniform(-8,2,s)
def pt(B_):  # a point on the boundary of the ball (40 digits)
    out=np.empty(B_.shape,object)
    for i in np.ndindex(B_.shape): out[i]=acb(B_.m[i].real,B_.m[i].imag)+acb(0,arb(rg.uniform(0,6.28))).exp()*arb(B_.r[i])
    return out
def chk(Bz,ex):
    global bad,n
    for i in np.ndindex(Bz.shape): n+=1; bad+=not (abs(ex[i]-acb(Bz.m[i].real,Bz.m[i].imag))<=arb(Bz.r[i]))
for t in range(60):
    rr=0 if t%2 else 1e-9; mk=lambda s:(lambda m:Ball(m,rr*np.abs(m)))(R(s))
    a,b=mk((2,2*rg.integers(2,20)+1)),mk((2,2*rg.integers(2,20)+1)); A,B2=pt(a),pt(b); na,nb=a.shape[1],b.shape[1]
    ex=np.empty((2,na+nb-1),object)
    for i in range(2):
        for k in range(na+nb-1): ex[i,k]=sum((A[i,j]*B2[i,k-j] for j in range(max(0,k-nb+1),min(na,k+1))),acb(0))
    M=(na+nb-2)//2; chk(conv(a,b,M),ex)
    c=mk((3,9)); d=mk((9,4)); C,D=pt(c),pt(d); chk(dot(c,d),np.array([[sum((C[i,j]*D[j,k] for j in range(9)),acb(0)) for k in range(4)] for i in range(3)],object))
    e,f=mk((5,5)),mk((5,5)); E,F=pt(e),pt(f); chk(e+f,E+F); chk(e*f,E*F); chk(e-f,E-F)
print('compared',n,'outside',bad)
