r"""First coefficients of sigma, alpha and F^2 in exact arithmetic (sympy).
"""
# exact rational algebra only
from sympy import *
S,e=symbols('S e');N=5   # tau=sum_{n=1}^N e^{2n} t_n(S), S=sech^2(xi/2)
def D2(p): # d^2/dxi^2 on polynomials in S
    p=Poly(p,S);return sum(c*(m*m*S**m-Rational(m*(2*m+1),2)*S**(m+1)) for (m,),c in p.terms())
# odd functions written as S' * p(S), S'^2=S^2(1-S)
def dodd(p): return diff(p,S)      # d/dxi p(S)=S' * p'(S)
def ser(x,k): return series(x,e,0,k).removeO()
tc=[Poly(ser(tan(e),2*N+4),e).coeff_monomial(e**(2*j+1)) for j in range(N+2)]
beta=ser(e/tan(e),2*N+3)
ts=[]
def trunc(p,k): 
    p=Poly(expand(p),e);return sum(c*e**m for (m,),c in p.terms() if m<=k)
for n in range(1,N+1):
    cs=symbols('c1:%d'%(n+1));tn=sum(c*S**(i+1) for i,c in enumerate(cs))
    tau=sum(e**(2*i+2)*t for i,t in enumerate(ts))+e**(2*n)*tn
    K=2*n+2
    # divide equation by e*S': lhs = d/dS (exp(3tau))/3 , rhs=beta*sin(theta)/(e S')
    g=0;pw=1
    for j in range(1,n+2):
        pw=trunc(pw*3*tau,K);g+=pw/factorial(j)
    lhs=diff(g,S)/3
    th=0;d=tau
    for j in range(0,n+2):
        th+=tc[j]*e**(2*j)*diff(d,S);d=D2(expand(d)) if d!=0 else 0
        d=expand(d)
    th=trunc(th,K);q=S**2*(1-S)*e**2
    s=th;t2=trunc(th*th*q,K);term=th
    for j in range(1,3):
        term=trunc(-term*t2/((2*j)*(2*j+1)),K);s+=term
    eq=Poly(trunc(lhs-beta*s,K),e).coeff_monomial(e**K)
    sol=solve(Poly(expand(eq),S).coeffs(),cs,dict=True)
    sol=[x for x in sol if x[cs[-1]]!=0] if n==1 else sol
    assert len(sol)==1,sol
    ts.append(expand(tn.subs(sol[0])));print(n,ts[-1],' crest',ts[-1].subs(S,1),flush=True)
t0=sum(e**(2*i+2)*t.subs(S,1) for i,t in enumerate(ts))
F2=ser(tan(e)/e,2*N+2)
sg=trunc(F2*ser(exp(3*t0),2*N+2),2*N);print('sigma',sg)
al=trunc((F2-F2*ser(exp(2*t0),2*N+2))/2,2*N);print('alpha',al)
# F2 as series in alpha and in t=1-sigma
for nm,x in(('alpha',al),('t',1-sg)):
    r=F2-1;out=[]
    pw=1
    for k in range(1,N+1):
        pw=trunc(pw*x,2*N);l=Poly(pw,e).coeff_monomial(e**(2*k));c=Poly(trunc(r,2*N)+e**99,e).coeff_monomial(e**(2*k))/l
        r=expand(r-c*pw);out.append(c)
    print('F^2-1 in',nm,out)
