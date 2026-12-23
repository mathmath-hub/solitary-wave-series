r"""p-adic convergence near the crest: valuation of the remainder in the equation as terms are added.
"""
from babenko import G,T,N,lam
from variational_test import *
from math import factorial as fa
def table(J):
    t={}
    for n in range(1,N+1):
        x=G[n]
        for j in range(J+1):t[n,j]=lam*x[0](Q(1));x=D(D(x))
    return t
J=3*N;t=table(J)
def ev(e,xi,M,shift):
    return sum((e**n*sum((t[n,shift+j]*xi**(2*j)/fa(2*j) for j in range(J-shift+1)),Q(0)) for n in range(1,M+1)),Q(0))
def sq(e,xi,M,shift):
    a=[sum((e**n*t[n,j] for n in range(1,M+1)),Q(0)) for j in range(J+1)]
    from math import comb
    b=[sum((comb(2*j,2*i)*a[i]*a[j-i] for i in range(j+1)),Q(0)) for j in range(J+1)]
    return sum((b[shift+j]*xi**(2*j)/fa(2*j) for j in range(J-shift+1)),Q(0))
for p,e,xi in((5,Q(25),Q(5)),(7,Q(7),Q(7)),(3,Q(27),Q(3)),(11,Q(11),Q(11))):
    out=[]
    for M in range(2,N+1,3):
        K=M+2;be=sum((T[k]*e**k for k in range(N+3)),Q(0))
        Ts=sum((T[k]*e**k*ev(e,xi,M,k) for k in range(K)),Q(0));T2=sum((T[k]*e**k*sq(e,xi,M,k) for k in range(K)),Q(0))
        s=ev(e,xi,M,0);out.append(v(p,Ts-be*s-be*(s*Ts+T2/2)))
    print('p',p,'ε²=',e,'ξ=',xi,'v(s)=',v(p,s),'valuations of the remainder',out)
