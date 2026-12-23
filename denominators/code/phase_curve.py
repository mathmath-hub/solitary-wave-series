r"""Random equations and random Lagrangians at the limit of the conditions: phase curve and
crest values (first method); then the extremal example u''=eps^2 u-(3/2)u^2+u^{p-1}/(2p^2).
Margins must be >= 0; in (ii) all numbers must be >= 1.   Usage: python phase_curve.py p R seed
"""
import random,sys
from variational_test import *
def curve(Nr,R):
    P_=[P([0,0,1,-1])]                      # P_0
    def mulx(a,b,o):return [sum((a[i]*b[k-i] for i in range(k+1)),Z) for k in range(o+1)]
    for r in range(1,R+1):
        P_.append(Z) ; o=r-1
        pp=[P_[i] for i in range(o+1)]
        ev={0:[P([0,1])]+[Z]*o}
        def even(i):
            if i not in ev:
                h=even(i-2);d1=[a.derivative() for a in h];d2=[a.derivative() for a in d1]
                dp=[a.derivative()*Q(1,2) for a in pp]
                ev[i]=[a+b for a,b in zip(mulx(d2,pp,o),mulx(d1,dp,o))]
            return ev[i]
        tot=Z
        for r0,poly in Nr.items():
            if not 1<=r0<=r:continue
            oo=r-r0
            for k,w in poly.items():
                pr=[P([1])]+[Z]*oo;odd=0
                for i in k:
                    f=even(i) if i%2==0 else [a.derivative() for a in even(i-1)]
                    odd+=i%2;pr=mulx(pr,f[:oo+1],oo)
                assert odd%2==0
                for _ in range(odd//2):pr=mulx(pr,pp[:oo+1],oo)
                tot+=w*pr[oo]
        P_[r]=(2*tot).integral()
        assert P_[r][0]==P_[r][1]==P_[r][2]==0 and P_[r].degree()<=r+3
    return P_
def crest(P_,R): # P(Γ*,x)=0, Γ*=1+...
    G=[Q(1)]
    for n in range(1,R+1):
        g=G+[Q(0)]
        pw=[Q(1)]+[Q(0)]*n;tot=Q(0)
        for q in range(0,R+5):
            for r in range(n+1):
                if q<=P_[r].degree():tot+=P_[r][q]*pw[n-r]
            pw=[sum((pw[i]*g[k-i] for i in range(k+1)),Q(0)) for k in range(n+1)]
        G.append(tot) # dP_0/dΓ(1)=-1
    return G
def vf(p,n):
    k=0
    while n:n//=p;k+=n
    return k
def satur(p,r):return -((2*r)//(p-3))
def rnd(p,R):
    N_={};m=(p-1)//2
    for k in range(2,R+2):
        c=Q(unit(p))*Q(p)**satur(p,k-1);dadd(N_.setdefault(k-1,{}),{(0,):c,(2*k,):-c})
    for r in range(1,R+1):
        for q in range(2,r+3):
            c=list(parts(q,2*(r+2)-2*q))
            for k in random.sample(c,min(len(c),2)):dadd(N_[r],{tuple(sorted(k)):Q(unit(p))*Q(p)**satur(p,r)})
    return N_
if __name__=='__main__':
    p=int(sys.argv[1]);R=int(sys.argv[2]);random.seed(int(sys.argv[3]))
    N_=rnd(p,R);P_=curve(N_,R);G=crest(P_,R)
    a=min(v(p,P_[r][q])*(p-3)+2*r+vf(p,q)*(p-3) for r in range(R+1) for q in range(P_[r].degree()+1))
    b=[v(p,G[r])*(p-3)+2*r+(r//(p-3))*(p-3) for r in range(R+1)]
    c=[v(p,G[r])*(p-3)+2*r for r in range(R+1)]
    print('p',p,'random equation: margin of the curve',a,'margin at the crest',min(b),'| against the bound without the second summand (may be negative)',min(c),flush=True)
    V=variational(p,R+1);P_=curve(V,R)
    m=(p-1)//2
    print('p',p,'random Lagrangian: margin of all coefficients',min(v(p,P_[r][q])*(p-3)+2*r for r in range(R+1) for q in range(P_[r].degree()+1)),
      '(ii) whole curve',[min(v(p,P_[k*(m-1)][q])+k for q in range(P_[k*(m-1)].degree()+1)) for k in range(1,99) if k*(m-1)<=R],flush=True)
    G2,dd=solve(V,R+1);print('  crest values agree with the direct solution:',[G2[n][0](Q(1)) for n in range(1,R+2)]==crest(P_,R))
    K=3;R2=K*(p-3);P_=curve({p-3:{(0,)*(p-1):Q(1,2*p*p)}},R2);G=crest(P_,R2)
    print('  extremal example: (k, v_p)',[(k,v(p,G[k*(p-3)])) for k in range(1,K+1)])
