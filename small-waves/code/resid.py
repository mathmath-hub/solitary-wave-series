"""Bound of the residual of the partial sum in the norm ∫W|.|, W=1+a|κ|, on the line k=e^{-iψ}κ: ||S_a-Φ(S_a)|| <= Cres(|ε|)·|ε|^{2P+2}, by closed-form moments (Arb)."""
import sys; from flint import arb,ctx; from fractions import Fraction as Fr; from ser import series,bern,fact; from math import comb
ctx.prec=100; pi=arb.pi(); A=lambda q:arb(q.numerator)/arb(q.denominator)
def qpolys(P):                                               # \hat S_n = Q_n(k²)·2k/sinh(πk), exact coefficients
    out=[]
    for u in series(P):
        Q=[Fr(0)]*(P+2); cur=[Fr(1)]
        for m in range(1,max(u)+1):
            for i,c in enumerate(cur): Q[i]+=u.get(m,Fr(0))*c
            f=Fr(1)/(m*(m+Fr(1,2))); cur=[f*((m*m*cur[i] if i<len(cur) else 0)+(cur[i-1] if i>0 else 0)) for i in range(len(cur)+1)]
        out.append(Q[:max(u)])
    return out
def residual(P,psi,smin,Mb,e0,a,J=None):
    """smin: lower bound of |1+z²/(nπ)²| in the sector; Mb: bound of |M|; returns coefficients so that ||ρ|| <= Σ_{m>=P+2} c_m |ε|^{2m-2}"""
    J=J or P+2; QS=qpolys(P); b=pi*psi.cos()
    mom=lambda i:2*arb(2)*2*arb(fact(i+1))*(1-arb(2)**(-(i+2)))*arb(i+2).zeta()/b**(i+2)        # ∫_R κ^i·2|κ|/sinh(b|κ|)
    m0=[mom(i) for i in range(4*J+2*P+10)]
    MO=lambda n,i:sum((abs(A(q))*(m0[i+2*l]+a*m0[i+2*l+1]) for l,q in enumerate(QS[n])),arb(0))  # ∫ W κ^i |S_n|
    Be=bern(2*J+4); t=[abs(A(Fr(2**(2*j))*Be[2*j]/fact(2*j))) for j in range(J+1)]; rem=2*arb(2*J+2).zeta()/pi**(2*J+2)
    ts=t+[rem/smin]; bs=t+[rem/(1-e0*e0/pi**2)]
    MT=[[MO(n,i) for i in range(2*J+3)] for n in range(P+1)]; c={}
    def ad(m,v):
        if m>=P+2: c[m]=c.get(m,arb(0))+v
    for n in range(P+1):
        for j in range(1,J+2): ad(j+n,ts[j]*MT[n][2*j]+bs[j]*MT[n][0])
    for x in range(P+1):
        for y in range(P+1):
            for j in range(J+2):
                v=ts[j]/2*(MT[x][2*j]*MT[y][0]+MT[x][0]*MT[y][2*j]+sum((comb(2*j,i)*MT[x][i]*MT[y][2*j-i] for i in range(2*j+1)),arb(0)))
                for l in range(J+2): ad(1+j+l+x+y,v*bs[l])
    be=(1-e0*e0/2); return {m:v*Mb/be for m,v in c.items()},MT
if __name__=='__main__':
    for P in range(1,8):
        c,_=residual(P,arb('.3'),arb('.56'),arb('3.3'),arb('.3'),arb('.3')); print(P,[(e,float(sum(v*arb(e)**(2*m-2) for m,v in c.items()))) for e in (.05,.1,.2,.3)])
