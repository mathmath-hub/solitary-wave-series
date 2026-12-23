r"""First computation of the series: sigma = F^2 q_c^3 as a series in eps^2 (exact rationals).
Usage: python series1.py N   -> sg.json (orders 0..N; gives g_0..g_{N-1})
"""
# same equations as mine.py, flint polynomials, with cached K_j, L_j
from flint import fmpq_poly as P, fmpq as Q
from math import factorial as f
import json,sys
N=int(sys.argv[1]);M=N+2
S=P([0,1]);W=P([0,0,1,-1])
s=[Q((-1)**k,f(2*k+1)) for k in range(M+1)];c=[Q((-1)**k,f(2*k)) for k in range(M+1)]
G=[]
for n in range(M+1): G.append(c[n]-sum((s[k]*G[n-k] for k in range(1,n+1)),Q(0)))
def D2(p): 
    d=p.derivative(); e=S*d            # e: k p_k
    return S*e.derivative()-S*(S*e.derivative()+e*Q(1,2))
A=[P([0]) for _ in range(M+1)];y=[P([0]) for _ in range(M+1)];dy=[P([0]) for _ in range(M+1)]
def put(n,q):
    for k in range(M+1-n):
        A[n+k]+=q*c[k]; y[n+k]+=q*s[k]; dy[n+k]=y[n+k].derivative(); q=D2(q)
def K(j):
    r=P([1 if j==0 else 0])+2*A[j]
    for i in range(1,j): r+=A[i]*A[j-i]
    q=P([0])
    for i in range(1,j-1): q+=dy[i]*dy[j-1-i]
    return r+q*W
def L(j):
    r=P([1 if j==0 else 0])
    for i in range(1,j+1): r-=2*y[i]*G[j-i]
    return r
a=Q(1,3);put(1,a*S)
def res(m,KK,LL):
    r=P([0])
    for j in range(m+1): r+=KK[j]*LL[m-j]
    return r-(1 if m==0 else 0)
KK=[K(0),K(1)];LL=[L(0),L(1)]
def linop(p): return 2*D2(p)*(c[1]-s[1])-2*G[1]*p-6*a*S*p
for n in range(2,N+1):
    # orders n and n+1 depend on P_n only through order n (fixed now) and n+1
    KK=KK[:n]+[K(n),K(n+1)];LL=LL[:n]+[L(n),L(n+1)]
    R=res(n+1,KK,LL);p=P([0])
    for k in range(n,0,-1):
        m=S**k;e=linop(m);x=-R[k+1]/e[k+1];p+=x*m;R+=x*e
    assert R==0,n
    put(n,p);KK=KK[:n]+[K(n)];LL=LL[:n]+[L(n)]
    if n<=12 or n==N: assert res(n+1,KK+[K(n+1)],LL+[L(n+1)])==0
def ser(a,b): return [sum((a[i]*b[n-i] for i in range(n+1)),Q(0)) for n in range(N+1)]
def inv(a):
    r=[]
    for n in range(N+1): r.append((Q(1 if n==0 else 0)-sum((a[i]*r[n-i] for i in range(1,n+1)),Q(0)))/a[0])
    return r
V=inv([Q(1)]+[A[n](Q(1)) for n in range(1,N+1)]);F2=inv(G[:N+1]);V2=ser(V,V);sg=ser(F2,ser(V,V2))
print([str(x) for x in sg[:7]])
json.dump([str(x) for x in sg],open('sg.json','w'))
al=[(p-q)/2 for p,q in zip(F2,ser(F2,V2))]
for nm,x in (('alpha',al),('t',[Q(0)]+[-u for u in sg[1:]])):
    r=F2[:];r[0]-=1;pw=[Q(1)]+[Q(0)]*N;o=[]
    for k in range(1,6):
        pw=ser(pw,x);q=r[k]/pw[k];r=[u-q*v for u,v in zip(r,pw)];o.append(str(q))
    print(nm,o)
