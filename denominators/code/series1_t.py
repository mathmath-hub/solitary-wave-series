r"""Turns sg.json into the coefficients g_n of F^2 = sum g_n t^n, t = 1 - sigma.   -> ft.json
"""
import json
from mpmath import *
from flint import fmpq as Q, fmpq_poly as P
mp.dps=120
sg=[Q(*map(int,(x.split('/')+['1'])[:2])) for x in json.load(open('sg.json'))];N=len(sg)-1
import math
# F2 = tan mu/mu series; t=1-sigma=z*T(z); invert (Lagrange)
c=[Q((-1)**k,math.factorial(2*k)) for k in range(N+1)];s=[Q((-1)**k,math.factorial(2*k+1)) for k in range(N+1)]
def tr(p): return P(p.coeffs()[:N])
def inv(p):  # power series inverse
    a=p.coeffs()+[Q(0)]*N;r=[]
    for n in range(N): r.append(((Q(1) if n==0 else Q(0))-sum((a[i]*r[n-i] for i in range(1,n+1)),Q(0)))/a[0])
    return P(r)
F=tr(P(s[:N])*inv(P(c[:N])));dF=F.derivative()
T=P([-x for x in sg[1:N+1]]);I=inv(T);pw=P([1]);f=[Q(1)]
for n in range(1,N):          # [t^n]H(z(t))=(1/n)[z^(n-1)] H'(z) T^{-n}
    pw=tr(pw*I);q=tr(dF*pw);f.append(q[n-1]/n)
print([str(x) for x in f[:5]])
m=lambda x:mpf(int(x.p))/int(x.q)
json.dump([str(x) for x in f],open('ft.json','w'))
