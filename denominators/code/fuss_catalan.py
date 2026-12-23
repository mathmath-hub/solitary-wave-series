r"""Fuss-Catalan congruence for g_n, and the analogue for the series in the wave height.
(needs ft.json)
"""
import json,sys
from math import comb
from flint import fmpq as Q, fmpq_series as Ser, ctx
g=[Q(*map(int,(x.split('/')+['1'])[:2])) for x in json.load(open('ft.json'))]
N=len(g)
leg=lambda a,p:(lambda r:r-p if r==p-1 else r)(pow(a%p,(p-1)//2,p))
def red(x,p):
    a,b=int(x.p),int(x.q); assert b%p,(x,p)
    return a*pow(b,-1,p)%p
primes=[q for q in range(5,2*N+2) if all(q%r for r in range(2,int(q**.5)+1))]
tot=bad=nz=0
for p in primes:
    m=(p-1)//2;k=1
    while 1+k*(m-1)<N:
        A=comb(m*k,k)//((m-1)*k+1)
        r=3*pow(2,-1,p)*pow(-leg(-6,p),k)*A%p
        l=red(Q(p)**k*g[1+k*(m-1)],p); tot+=1;bad+=l!=r;nz+=r!=0;k+=1
print('g_n: pairs (p,k) checked',tot,'mismatches',bad,'nonzero residues',nz)
M=min(N,120);ctx.cap=M
F=Ser(g[:M]);t=Ser([0,1]);r=(1-t)/F
al=F/2*(1-((r.log())*Q(2,3)).exp())
inv=al.reversion();FA=F(inv);a=[FA[i] for i in range(M-1)]
print('F²(α)',[str(x) for x in a[:5]])
tot=bad=0
for p in [q for q in primes if q<2*M]:
    m=(p-1)//2;k=1
    while 1+k*(m-1)<M-1:
        l=red(Q(p)**k*a[1+k*(m-1)],p);r=(-leg(-3,p))%p if k==1 else 0
        tot+=1;bad+=l!=r;k+=1
print('series in alpha: checked',tot,'mismatches',bad)
