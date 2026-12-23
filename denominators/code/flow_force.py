r"""The flow-force identity L[g^2/(1+g)] = beta (Lg)^2 as an identity in S.
Usage: python flow_force.py G<N>.pkl N
"""
import pickle,sys
from flint import fmpq as Q, fmpq_poly as P, nmod_poly
from math import factorial as fa
G,g,sg=pickle.load(open(sys.argv[1],'rb'));N=int(sys.argv[2])
S=P([0,1]);S2=S*S-S*S*S;Z=P([0])
def D2(p): d=p.derivative(); return d.derivative()*S2+d*(S-Q(3,2)*S*S)
Gn=[P([Q(*x) for x in G[n]]) for n in range(len(G))];Gn[0]=Z
W=[P([1])]+[Z]*N
for n in range(1,N+1): W[n]=-sum((Gn[k]*W[n-k] for k in range(1,n+1)),Z)
H=[Gn[n]+W[n] for n in range(N+1)];H[0]=Z      # g+1/(1+g)-1 = g^2/(1+g)
s_=[Q((-3)**k,fa(2*k+1)) for k in range(N+4)];c_=[Q((-3)**k,fa(2*k)) for k in range(N+4)];be=[]
for n in range(N+1): be.append(c_[n]-sum((be[i]*s_[n-i] for i in range(n)),Q(0)))
def L(A):
    R=[Z]*(N+1)
    for n in range(1,N+1):
        q=A[n]
        for k in range(N-n+1): R[n+k]+=s_[k]*q; q=D2(q)
    return R
l=L(H);s=L(Gn);s2=[sum((s[i]*s[n-i] for i in range(n+1)),Z) for n in range(N+1)]
print('identity holds for nu^1..nu^%d:'%N,all(l[n]==sum((be[i]*s2[n-i] for i in range(n+1)),Z) for n in range(N+1)))
def v(p,x):
    a,b=int(x.p),int(x.q);k=0
    while a%p==0:a//=p;k+=1
    while b%p==0:b//=p;k-=1
    return k
m=10**6
for n in range(1,N+1):
    q=Gn[n]
    for k in range(60):
        x=q(Q(1)); m=min(m,v(2,x)+bin(k).count('1') if x!=0 else m); q=D2(q)
print('2-adic: min of v2(d^{2k}g_n(0))+s2(k) (n<=%d,k<60)='%N,m)
for p,n in ((5,16),(7,29),(11,89)):
    if n>=len(Gn): continue
    e=max(-v(p,Gn[n][k]) for k in range(1,n+1) if Gn[n][k]!=0)
    r=[Gn[n][k]*Q(p)**e for k in range(n+1)]
    f=nmod_poly([int(x.p)*pow(int(x.q),-1,p)%p for x in r],p)
    b=nmod_poly([0,1],p)*nmod_poly([1,-1],p)**((p+1)//2)
    print(p,'n=%d exponent %d bound %d'%(n,e,2*(n-1)//(p-3)),' remainder mod S(1-S)^((p+1)/2):',f%b,' quotient:',f//b)
