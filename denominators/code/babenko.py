r"""Solves the Lagrangian (Babenko type) form of the water-wave equation separately and compares
the resulting g_n with ft.json.
"""
import json
from flint import fmpq as Q, fmpq_series as Ser, ctx
from math import factorial as fa
from variational_test import *
N=14
sn=[Q((-1)**k,fa(2*k+1)) for k in range(N+3)];cs=[Q((-1)**k,fa(2*k)) for k in range(N+3)]
T=[]
for n in range(N+3):T.append(cs[n]-sum((T[i]*sn[n-i] for i in range(n)),Q(0)))
# T(∂)-β=Σ T_k(∂^2k-ε^2k), T_1=-1/3
lam=Q(1,3);Nr={}
# (1/ε^2)(T-β)Γ·... : Σ T_k ε^{2k-2}(∂^{2k}-1)Γ = lam β(½T(Γ²)+ΓTΓ)
def Tcoef(k):return T[k]
quad={} # r -> diffpoly of β(½T(Γ²)+ΓTΓ)
base={}
for k in range(N+1):
    d={(0,0):Q(1,2)}
    for _ in range(2*k):d=dD(d)
    dadd(d,{(0,2*k):Q(1)})
    base[k]={a:w*T[k] for a,w in d.items()}
for r in range(N+1):
    q={}
    for k in range(r+1):dadd(q,base[k],T[r-k])
    quad[r]=q
# -1/3(Γ''-Γ)+Σ_{k>=2}... = lam*quad ; Γ''=Γ+3Σ_{k>=2}T_kε^{2k-2}(∂^2k-1)Γ-3lam quad
for k in range(2,N+1):dadd(Nr.setdefault(k-1,{}),{(2*k,):3*T[k],(0,):-3*T[k]})
print('leading quadratic terms',{k:-3*lam*w for k,w in quad[0].items()})
for r in range(1,N):dadd(Nr.setdefault(r,{}),quad[r],-3*lam)
G,dd=solve(Nr,N)
ctx.cap=N+1
al=Ser([Q(0)]+[lam*G[n][0](Q(1)) for n in range(1,N+1)]) # in e=ε²
F=1/Ser(T[:N+1]);t=1-F*((1-2*al/F).log()*Q(3,2)).exp()
g=F(t.reversion())
f=json.load(open('ft.json'))
print('agrees with ft.json:',all(g[i]==Q(*map(int,(f[i].split('/')+['1'])[:2])) for i in range(N)),g[2],g[3])
