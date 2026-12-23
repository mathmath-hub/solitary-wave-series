r"""Theorem on denominators of g_n (p = 2, 3, p >= 5), and the periods modulo powers of 2.
The lines on g_n(S) concern coefficients of powers of S, where the bounds are NOT claimed
and do fail for large n.   Usage: python denominators.py N   (needs G<N>.pkl)
"""
import sys,pickle
from fractions import Fraction as F
from math import factorial
N=int(sys.argv[1]);G,g,sg=pickle.load(open('G%d.pkl'%N,'rb'))
def v(p,a,b=1):
    k=0
    if a==0:return None
    while a%p==0:a//=p;k+=1
    while b%p==0:b//=p;k-=1
    return k
pr=[p for p in range(3,2*N+3) if all(p%q for q in range(2,int(p**.5)+1))]
def rest(x):
    for p in [2]+pr:
        while x%p==0:x//=p
    return x
bad=[];badS=[];l3=[];r=[]
for n in range(1,N+1):
    a,b=g[n]
    if v(2,a,b)!=-(3*n-2+v(2,factorial(n))): bad.append(('B',n))
    if rest(b)!=1 or b%3==0: r.append(n)
    for p in pr[1:]:
        if v(p,a,b)< -(2*(n-1)//(p-3)): bad.append((p,n))
    for m,(a,b) in enumerate(G[n]):
        if a==0: continue
        if b%3==0: l3.append((n,m))
        for p in pr[1:]:
            if p>2*n+3:break
            if v(p,a,b)< -(2*(n-1)//(p-3)): badS.append((p,n,m))
print('g_n: counterexamples to the exponent of 2 and to the bounds for p>=5:',bad,' n with a 3 or a prime > 2N+2 in the denominator:',r[:5]);print('coefficients in S (no claim): bound for p>=5 fails at (p,n,power):',badS[:10],' 3 in the denominator:',l3[:10])
print('coefficients in S: min_m v2 + 2(n-1):',[min(v(2,a,b) for a,b in G[n] if a)+2*(n-1) for n in range(1,30)])
print('  v2 + 2(n-1) - 2m:',[min(v(2,a,b)-2*m for m,(a,b) in enumerate(G[n]) if a)+2*(n-1) for n in range(1,30)])
u=[F(*g[n])*2**(3*n-2)*factorial(n) for n in range(2,N+1)]   # n>=2, as in the remark
print('w_n=2^(3n-2) n! g_n, n>=2:',end=' ')
for k in range(2,8):
    M=2**k;w=[x.numerator*pow(x.denominator,-1,M)%M for x in u]
    per=next((q for q in range(1,N//2) if all(w[i]==w[i+q] for i in range(len(w)-q))),None);print('mod',M,'has period',per,end='; ')
print()
