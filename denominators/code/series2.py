r"""Second, independent computation of g_n (recursion for the logarithm of the bottom speed);
compares with ft.json.   Usage: python series2.py N   -> G<N>.pkl
"""
import sys,pickle,time
from flint import fmpq as Q, fmpq_poly as P
from math import factorial as fa
N=int(sys.argv[1]);t0=time.time()
S=P([0,1]);Z=P([0]);S2=S*S-S*S*S
def D2(p): d=p.derivative(); return d.derivative()*S2+d*(S-Q(3,2)*S*S)
c=[Q((-3)**k,fa(2*k)) for k in range(N+3)];s=[Q((-3)**k,fa(2*k+1)) for k in range(N+3)]
be=[]
for n in range(N+3): be.append(c[n]-sum((be[i]*s[n-i] for i in range(n)),Q(0)))
T=[Z]*(N+2); tau=[Z]*(N+2); Th=[Z]*(N+2)
ds=[[] for _ in range(N+2)]                # ds[n][k]=D^{2k}T_n
E=[P([1])]+[Z]*(N+1); sn=[Z]*(N+2); cs=[P([1])]+[Z]*(N+1)
half=Q(1,2)
def lin(W,n,kmax): 
    r=Z
    for k in range(0,n):
        if k<=kmax and n-k>=1 and len(ds[n-k])>k: r+=W[k]*ds[n-k][k]
    return r
def setup(n):
    tau[n]=lin(c,n,n); Th[n]=lin(s,n,n).derivative()
def exp_sin(n):
    E[n]=sum((3*k*tau[k]*E[n-k] for k in range(1,n+1)),Z)/n
    cs[n]=-3*S2*sum(((k+half)*Th[k]*sn[n-1-k] for k in range(1,n)),Z)/n
    sn[n]=sum(((k+half)*Th[k]*cs[n-k] for k in range(1,n+1)),Z)/(n+half)
def residual(n): return E[n].derivative()-3*sum((be[i]*sn[n-i] for i in range(n)),Z)
def integ(p): return p.integral()
for n in range(1,N+1):
    if n==1:
        def tryit(a):
            ds[1]=[a*S];ds[1].append(D2(a*S));ds[1].append(D2(ds[1][1]))
            setup(1);exp_sin(1);tau[2]=c[1]*ds[1][1];Th[2]=(s[1]*ds[1][1]).derivative();exp_sin(2)
            return residual(2)
        # residual(2)= a*L + a^2*M
        r1=tryit(Q(1));r2=tryit(Q(2)); M=(r2-2*r1)/2;L=r1-M
        a=None
        for k in range(4):
            if M[k]!=0: a=-L[k]/M[k];break
        assert tryit(a)==Z; print('T1=',a,'S')
        ds[1]=[a*S]
        for k in range(N+1): ds[1].append(D2(ds[1][-1]))
        T[1]=a*S; continue
    ds[n]=[]
    setup(n);exp_sin(n)
    tau[n+1]=lin(c,n+1,n+1);Th[n+1]=lin(s,n+1,n+1).derivative()
    exp_sin(n+1)
    r=integ(residual(n+1))
    k1=3*(c[1]-s[1]); k0=-3*be[1]; k2=9*a
    # k1 D2 T + k0 T + k2 S T = -r ; D2 S^m=m^2S^m-(m^2+m/2)S^{m+1}
    co=[Q(0)]*(n+2)
    for m in range(n,0,-1):
        rhs=-r[m+1]-(k1*(m+1)**2+k0)*co[m+1]
        co[m]=rhs/(-k1*(Q(m*m)+Q(m,2))+k2)
    T[n]=P(co)
    ds[n]=[T[n]]
    for k in range(N+1-n+1): ds[n].append(D2(ds[n][-1]))
    setup(n);exp_sin(n)
    tau[n+1]=lin(c,n+1,n+1);Th[n+1]=lin(s,n+1,n+1).derivative();exp_sin(n+1)
    assert residual(n+1)==Z,n
print('recursion done, %.0fs'%(time.time()-t0),flush=True)
# sigma(nu)=F2*E(S=1)
inv=[]  # F2 = 1/beta
for n in range(N+1): inv.append((Q(1) if n==0 else Q(0))-sum((be[n-i]*inv[i] for i in range(n)),Q(0)))
e1=[E[n](Q(1)) for n in range(N+1)]
sg=[sum((inv[i]*e1[n-i] for i in range(n+1)),Q(0)) for n in range(N+1)]
t=P([Q(0)]+[-x for x in sg[1:]])
def trunc(p,M): return P([p[i] for i in range(M)])
def mul(a,b,M): return trunc(a*b,M)
u=P([t[i+1] for i in range(N)])
I=P([1/u[0]]);k=1
while k<N: k=min(2*k,N); I=mul(I,2-mul(u,I,k),k)
dF=P(inv).derivative(); pw=P([1]); g=[Q(1)]
for n in range(1,N+1):   # Lagrange: [t^n]F = (1/n)[nu^{n-1}] F'(nu) (nu/t)^n
    pw=mul(pw,I,N); g.append(sum((dF[i]*pw[n-1-i] for i in range(n)),Q(0))/n)
import json
ft=[Q(*map(int,(x.split('/')+['1'])[:2])) for x in json.load(open('ft.json'))]
print('g',[str(x) for x in g[:6]]);print('agrees with ft.json:',all(g[n]==ft[n] for n in range(N+1)),'n<=',N)
G=[P([1])]+[Z]*N
for n in range(1,N+1): G[n]=-sum((k*T[k]*G[n-k] for k in range(1,n+1)),Z)/n
pickle.dump(([[ (int(x[i].p),int(x[i].q)) for i in range(len(G)+1)] for x in G],[(int(x.p),int(x.q)) for x in g],[(int(x.p),int(x.q)) for x in sg]),open('G%d.pkl'%N,'wb'))
print('%.0fs'%(time.time()-t0))
