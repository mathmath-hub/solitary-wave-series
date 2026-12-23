"""Long-wave series of the periodic wave (Babenko-type equation, horizontal period 2π, even S with mean 0), label (B).
(T-β)S = β(S·TS + T(S²)/2) + const, T: multiplier z coth z (z=εn), β = 1+ε²·E2(e^{-2T})/3.
S = Σ ε^{2j} S_j, S_1 = cnoidal wave (2/3) n/sinh(nT) (Fourier coefficients). High precision; only midpoints are used."""
from flint import arb, arb_mat, arb_series, ctx, arb_poly
import sys, pickle
def E2(T,N=4000):
    q=(-2*T).exp(); s=arb(0); p=arb(1)
    for n in range(1,N):
        p*=q; s+=n*p/(1-p)
        if p<arb(10)**(-ctx.dps-5): break
    return 1-24*s
def mid(x): return x.mid()
def conv(a,b,N):               # product of even functions given by Fourier coefficients a[0..N]
    A=arb_poly(a[:0:-1]+a); B=arb_poly(b[:0:-1]+b); C=A*B
    return [C[2*N+n].mid() for n in range(N+1)]
def series(T,J,N,dps):
    ctx.dps=dps; T=arb(T); b=E2(T)/3
    # z coth z = Σ 2^{2k}B_{2k} z^{2k}/(2k)!
    t=[ (arb(4)**k)*arb.bernoulli(2*k)/arb.gamma(arb(2*k+1)) if k else arb(1) for k in range(J+3)]
    s=[None,[arb(0)]+[(arb(2)/3*n/(n*T).sinh()).mid() for n in range(1,N+1)]]
    # linear operator (n²/3 - b)v - 3[S1 v]_n , n=1..N
    s1=s[1]; g=lambda m: s1[abs(m)] if abs(m)<=N else arb(0)
    M=arb_mat(N,N,[ (arb(n*n)/3-b if n==m else arb(0))-3*(g(n-m)+g(n+m)) for n in range(1,N+1) for m in range(1,N+1)])
    I=M.inv(); I=arb_mat(N,N,[e.mid() for e in I.entries()])
    W=[[t[k]*arb(n*n)**k if k else arb(1) for n in range(N+1)] for k in range(J+2)]
    cT={}; cS={}
    def ts(p):                 # (TS)_p without the unknown s[j]; final values are cached
        if p in cT: return cT[p]
        r=[arb(0)]*(N+1)
        for i in range(1,min(p,len(s)-1)+1):
            w=W[p-i]; r=[(u+a*b_).mid() for u,a,b_ in zip(r,w,s[i])]
        if p<len(s): cT[p]=r
        return r
    def sqr(p):                # (S²)_p
        if p in cS: return cS[p]
        r=[arb(0)]*(N+1)
        for i in range(1,p):
            if i<len(s) and p-i<len(s) and i<=p-i:
                c=conv(s[i],s[p-i],N); f=1 if i==p-i else 2
                r=[(u+f*v).mid() for u,v in zip(r,c)]
        if p<=len(s): cS[p]=r
        return r
    def Q(p):
        r=[arb(0)]*(N+1)
        for i in range(1,p):
            if i<len(s): r=[(u+v).mid() for u,v in zip(r,conv(s[i],ts(p-i),N))]
        for k in range(0,p-1):
            sq=sqr(p-k); w=W[k]; r=[(u+a*v/2).mid() for u,a,v in zip(r,w,sq)]
        return r
    Qp=None
    for j in range(2,J+1):     # solve the equation at ε^{2(j+1)} for S_j
        q0=Qp if Qp is not None else Q(j); q1=Q(j+1)
        rhs=[u+b*v for u,v in zip(q1,q0)]
        for k in range(2,j+1): rhs=[(u-a*v).mid() for u,a,v in zip(rhs,W[k],s[j+1-k])]
        v=I*arb_mat(N,1,[r.mid() for r in rhs[1:]])
        s.append([arb(0)]+[v[i,0].mid() for i in range(N)])
    return s,b
