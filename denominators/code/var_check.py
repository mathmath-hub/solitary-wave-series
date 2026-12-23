r"""Independent implementation (second method): any Lagrangian given by monomials.
The final test uses an equation with unbounded denominators in every Lagrangian: there the bound fails.
"""
import random,sys
from flint import fmpq as Q, fmpq_poly as P
S=P([0,1]);S2=S*S-S*S*S;h=Q(1,2)
def v(p,x):
    if x==0: return 10**6
    a,b=int(x.p),int(x.q);k=0
    while a%p==0:a//=p;k+=1
    while b%p==0:b//=p;k-=1
    return k
def D(f): a,b=f; return (b.derivative()*S2+b*(S-Q(3,2)*S*S),a.derivative())
def mul(f,g): return (f[0]*g[0]+S2*f[1]*g[1],f[0]*g[1]+f[1]*g[0])
def add(f,g): return (f[0]+g[0],f[1]+g[1])
O=(P([0]),P([0]))
class Ser:
    def __init__(s,c): s.c=c
def smul(A,B,N):
    r=[O]*N
    for i,a in enumerate(A):
        if a==O: continue
        for j,b in enumerate(B[:N-i]):
            if b!=O: r[i+j]=add(r[i+j],mul(a,b))
    return r
def sD(A,k=1):
    for _ in range(k): A=[D(a) for a in A]
    return A
def sc(A,c,sh,N): return ([O]*sh+[(a[0]*c,a[1]*c) for a in A])[:N]
def sadd(A,B): return [add(a,b) for a,b in zip(A,B)]
def EL(G,terms,N):
    R=[O]*N; der={}
    for c,r,idx in terms:
        for q in range(len(idx)):
            pr=[(P([1]),P([0]))]+[O]*(N-1)
            for t,i in enumerate(idx):
                if t!=q:
                    if i not in der: der[i]=sD(G,i)
                    pr=smul(pr,der[i],N)
            R=sadd(R,sc(sD(pr,idx[q]),c*(-1)**idx[q],r,N))
    return R
def solve(res,G1,d1,N):
    G=[(G1*S,P([0]))]
    for n in range(2,N+1):
        r=res(G+[O],n)[n-1]; assert r[1]==P([0]); r=r[0]; M=r.degree(); a=[Q(0)]*(M+2)
        assert r[0]==0 and r[1]==0
        for m in range(M-1,0,-1): a[m]=(-r[m+1]/d1-((m+1)**2-1)*a[m+1])/(-(Q(m*m)+Q(m,2)-3))
        G=G+[(P(a),P([0]))]
        assert res(G,n)[n-1]==O
    return G
def crest(p,G,J=8):
    out=[]
    for a in G:
        m=10**6;f=a
        for _ in range(J): m=min(m,v(p,f[0](Q(1))));f=D(f)
        out.append(m)
    return out
if __name__=='__main__':
    random.seed(11)
    for p in (5,7):
        N=14 if p==5 else 13; m=(p-1)//2
        for mode in ('all terms may reach the limit','strict except d_m','strict except one nonlinear term with e=p-3'):
            cof=lambda e,eq:Q(random.choice([z for z in range(-30,31) if z%p]),random.choice([1,2,3,4]))/Q(p)**((e//(p-3)) if eq else max(0,-(-e//(p-3))-1))
            d1,b=Q(2),Q(-4,3) if p!=3 else Q(1); T=[(-d1*h,0,(0,0)),(-d1*h,0,(1,1)),(b/3,0,(0,0,0))]
            for k in range(2,N+1):
                e=2*(k-1); dk=cof(e,mode[0]=='a' or k==m); T+= [(dk*h*(-1)**k,k-1,(k,k)),(-dk*h,k-1,(0,0))]
            mons=[]
            for e in range(2,2*N,2):
                for _ in range(3 if e<=8 else 1):
                    while True:
                        dg=random.randint(3,5); left=6+e-2*dg
                        if left>=0: break
                    dd=2*random.randint(0,left//2); idx=[0]*dg
                    for _ in range(dd): idx[random.randrange(dg)]+=1
                    eq=mode[0]=='a' or (mode.startswith('strict except one') and e==p-3 and not mons_eq) if (mons_eq:=any(x[3] for x in mons)) or True else False
                    mons.append((cof(e,eq),e//2,tuple(idx),eq))
            T+=[x[:3] for x in mons]
            G=solve(lambda G,n:EL(G,T,n),3*d1/(2*b),d1,N); w=crest(p,G); bd=[Q(2*n,p-3) for n in range(N)]
            print('p',p,mode,'\n   v',w,'\n   violations of (i)',[n+1 for n in range(N) if w[n]<-bd[n]],' violations of (ii)',[n+1 for n in range(1,N) if w[n]<=-bd[n]],flush=True)
    for p in (5,7,11):
        m=(p-1)//2
        for q in (2,1):
            N=2*(p-2)
            def res(G,n):
                dd=sD(G,2)[:n]; R=sadd(dd,sc(G,Q(-1),0,n)); R=sadd(R,sc(smul(G,G,n),Q(3,2),0,n)); pr=dd
                for _ in range(m-1): pr=smul(pr,dd,n)
                return sadd(R,sc(pr,-Q(1)/Q(p)**q,p-3,n)[:n])
            G=solve(res,Q(1),Q(1),p-2+1); w=crest(p,G); print('example without the Lagrangian condition: p',p,'p^-%d'%q,'v of u_n(0) at n=p-2:',v(p,G[p-3][0](Q(1))),'bound',-2,' nonzero n',[n+1 for n in range(len(G)) if n and G[n]!=O])
