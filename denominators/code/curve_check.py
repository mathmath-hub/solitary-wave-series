r"""Second method for the phase curve: solve for the wave first, then express Gamma'^2 in Gamma.
Random equations (A) and random Lagrangians (B).
"""
import random,sys
sys.path.insert(0,'.')
from var_check import *
from math import comb
def eqres(terms):              # Γ''-Γ+3/2Γ^2 - Σ c x^r ΠΓ^(i)
    def res(G,n):
        der={0:G,2:sD(G,2)}
        R=sadd(sadd(der[2],sc(G,Q(-1),0,n)),sc(smul(G,G,n),Q(3,2),0,n))
        for c,r,idx in terms:
            if r>=n: continue
            pr=[(P([1]),P([0]))]+[O]*(n-1)
            for i in idx:
                if i not in der: der[i]=sD(G,i)
                pr=smul(pr,der[i],n)
            R=sadd(R,sc(pr,-c,r,n))
        return R
    return res
def curve(G):
    N=len(G); d=sD(G); L=smul(d,d,N); pw=[[(P([1]),P([0]))]+[O]*(N-1)]; Ps=[]
    for r in range(N):
        q=L[r]; assert q[1]==P([0]); Ps.append(q[0])
        while len(pw)<=q[0].degree(): pw.append(smul(pw[-1],G,N))
        for k in range(q[0].degree()+1):
            if q[0][k]!=0: L=sadd(L,sc(pw[k],-q[0][k],r,N))
    assert all(a==O for a in L); return Ps
def cv(p,Ps): return [min([v(p,q[k]) for k in range(q.degree()+1)] or [10**6]) for q in Ps]
def eqterms(p,N,rnd):
    T=[]
    for r in range(1,N):
        e=2*r; c=lambda:Q(rnd.choice([z for z in range(-20,21) if z%p]))/Q(p)**(e//(p-3))
        if r<=6: a=c(); T+=[(a,r,(2*r+2,)),(-a,r,(0,))]
        for _ in range(3 if r<=5 else 1):
            dg=rnd.randint(2,min(6,r+2)); left=4+e-2*dg; dd=2*rnd.randint(0,min(left//2,4)); idx=[0]*dg
            for _ in range(dd): idx[rnd.randrange(dg)]+=1
            T.append((c(),r,tuple(sorted(idx))))
        T.append((c(),r,(0,)*(r+2)))
    return T
rnd=random.Random(2)
if __name__=='__main__':
    for p,N,K in ((5,11,3),(7,11,3),(11,11,1)):
        for _ in range(K):
            G=solve(eqres(eqterms(p,N,rnd)),Q(1),Q(1),N); w=crest(p,G,10); Ps=curve(G)
            bA=[Q(-2*r,p-3)-r//(p-3) for r in range(N)]
            print('A p',p,'violations',[r+1 for r in range(N) if w[r]<bA[r]],'equality at n',[r+1 for r in range(1,N) if w[r]==bA[r]],'below the bound without the second summand at n',[r+1 for r in range(N) if w[r]<Q(-2*r,p-3)],
                  'degree<=r+3',all(Ps[r].degree()<=r+3 for r in range(N)),'only G^3 and higher',all(Ps[r][k]==0 for r in range(1,N) for k in range(3)),
                  'q! condition',all(v(p,Ps[r][q])>=Q(-2*r,p-3)-v(p,Q(__import__('math').factorial(q))) for r in range(N) for q in range(3,Ps[r].degree()+1)),flush=True)
    for p,N in ((5,10),(7,10)):
        m=(p-1)//2
        for strict in (0,1):
            f=lambda e,eq:Q(rnd.choice([z for z in range(-20,21) if z%p]))/Q(p)**((e//(p-3)) if eq else max(0,-(-e//(p-3))-1))
            T=[(-h*2,0,(0,0)),(-h*2,0,(1,1)),(Q(-4,9),0,(0,0,0))]
            for k in range(2,N+1):
                dk=f(2*k-2,not strict or k==m); T+=[(dk*h*(-1)**k,k-1,(k,k)),(-dk*h,k-1,(0,0))]
            for r in range(1,N):
                for _ in range(2):
                    dg=rnd.randint(3,min(5,r+3)); left=6+2*r-2*dg; idx=[0]*dg
                    for _ in range(2*rnd.randint(0,min(left//2,4))): idx[rnd.randrange(dg)]+=1
                    T.append((f(2*r,not strict),r,tuple(idx)))
            G=solve(lambda G,n:EL(G,T,n),Q(-9,4),Q(2),N); c=cv(p,curve(sc(G,Q(-4,9),0,N)))
            print('B p',p,'strict' if strict else 'limit','v(P_r)',c,'violations',[r for r in range(1,N) if (c[r]<=Q(-2*r,p-3) if strict else c[r]<Q(-2*r,p-3))],flush=True)
    for p,K in ((5,6),(7,5),(11,3)):
        G=solve(eqres([(h/Q(p)**2,1,(0,)*(p-1))]),Q(1),Q(1),K+1)
        print('extremal example p',p,[v(p,g[0](Q(1))) for g in G],'agrees with the formula',all(G[k][0](Q(1))==Q(comb((p-2)*k,k),((p-3)*k+1)*p**(3*k)) for k in range(K+1)))
    for p,K in ((5,3),(7,2),(11,2)):
        r=2*p-3; c=2*r//(p-3)+1; q=(P([0,1])*P([1,-1]))**p; dq=q.derivative()*h/Q(p)**c
        G=solve(eqres([(dq[k],1,(0,)*k) for k in range(dq.degree()+1) if dq[k]!=0]),Q(1),Q(1),K+1); w=crest(p,G,8*p+4); cc=cv(p,curve(G))
        print('example of the remark, p',p,'c',c,'crest',w,'curve',cc,'bound',[str(Q(-2*r*k,p-3)) for k in range(K+1)],flush=True)
