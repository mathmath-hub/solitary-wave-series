# Checks for "Primes in the denominators of solitary-wave series": Theorems A(b) and B, any power q.
# The proofs do not depend on this program.
# compare direct elimination of (PH) with the closed system, any q; polys over F_p as dict lists, series in tau
import sys
def run(q,p,K):
    m=(p-1)//2
    def add(a,b,s=1):
        n=max(len(a),len(b)); r=[0]*n
        for i,c in enumerate(a): r[i]=c
        for i,c in enumerate(b): r[i]=(r[i]+s*c)%p
        while r and r[-1]==0: r.pop()
        return r
    def mul(a,b):
        if not a or not b: return []
        r=[0]*(len(a)+len(b)-1)
        for i,c in enumerate(a):
            if c:
                for j,d in enumerate(b): r[i+j]=(r[i+j]+c*d)%p
        while r and r[-1]==0: r.pop()
        return r
    def d(a):
        r=[(i*c)%p for i,c in enumerate(a)][1:]
        while r and r[-1]==0: r.pop()
        return r
    sm=lambda A,B:[__import__('functools').reduce(add,[mul(A[i],B[k-i]) for i in range(k+1)],[]) for k in range(K+1)]
    sa=lambda A,B,s=1:[add(x,y,s) for x,y in zip(A,B)]
    sc=lambda c,A:[[ (c*x)%p for x in a] if c%p else [] for a in A]
    sh=lambda A:[[]]+A[:-1]
    D=lambda A:[d(a) for a in A]
    Z=lambda a:[a]+[[] for _ in range(K)]
    half=(p+1)//2
    P0=[0,0,1]+[0]*(q-2)+[p-1]
    def dd(h,P): return sa(sm(D(D(h)),P),sc(half,sm(D(h),D(P))))
    def H(P):   # J by definition, elimination of derivatives; even der e[i]=u^(2i), odd = D(e[i]) u'
        e=[Z([0,1])]
        for i in range(m): e.append(dd(e[-1],P))
        def pr(a,b): # u^(a) u^(b), a+b even
            if a%2==0: return sm(e[a//2],e[b//2])
            return sm(sm(D(e[a//2]),D(e[b//2])),P)
        J=Z([])
        for i in range(1,m): J=sa(J,sc((-1)**(i+1),pr(2*m-i,i)))
        J=sa(J,sc(half*(-1)**(m+1),pr(m,m)))
        return sa(Z([0,0,half]),J,-1)
    P=Z(P0)
    for _ in range(K): P=sa(Z(P0),sc(-2,sh(H(P))))
    # closed: coefficients in F_p[w]: bivariate poly u^i w^j -> encode w=u^N with N big
    N=(q+1)*m*2+7*p
    def W(poly2): return poly2
    A=Z([1]);B=Z([]);C=Z([])
    def powm(X):
        R=Z([1])
        for _ in range(m): R=sm(R,X)
        return R
    def coef(R,n): # coefficient of u^n as poly in w (encoded by N)
        out=[]
        for a in R:
            r=[0]*len(a)
            for i,c in enumerate(a):
                if c and i%N==n: r[i]=c
            pass
            r2=[0]*len(a)
            for i,c in enumerate(r):
                if c: r2[i-n]=c
            while r2 and r2[-1]==0: r2.pop()
            out.append(r2)
        return out
    def sw(X,j): return [([0]*(N*j)+a) if a else [] for a in X]
    U2=Z([0,0,1]);U=Z([0,1]);one=Z([1])
    for _ in range(K+1):
        Pi=sa(sa(sa(sm(A,U2),Z([0]*(q+1)+[1]),-1),sc(2,sm(B,U))),C)
        R=powm(Pi)
        S=[Z([]) for _ in range(3)]
        for j in range(3):
            i=0
            while p*i+p-1-j<=(q+1)*m:
                S[j]=sa(S[j],sw(coef(R,p*i+p-1-j),i)); i+=1
        A=sa(sa(one,sh(one),-1),sh(S[0])); B=sc(-1,sh(S[1])); C=sh(S[2])
    out=[]
    for a in Pi:
        r=[]
        for i,c in enumerate(a):
            if c:
                r=add(r,[0]*(i%N+p*(i//N))+[c])
        out.append(r)
    return P==out, [len(x) for x in P], all(not x for x in P[1:])
for q,p,K in [(2,5,4),(2,7,3),(3,5,4),(3,7,3),(4,7,3),(4,11,1),(5,5,2),(5,7,3),(6,11,1),(7,5,2),(5,11,1)]:
    print(q,p,K,run(q,p,K),flush=True)
print('criterion')
bad=0;n=0
for p in (5,7,11,13,17,19):
    for q in range(2,16):
        if (q*q-1)%p==0: continue
        c=pow(q-1,-1,p); j=next(j for j in range(q-1) if (j*p+1)%(q-1)==0) if q>2 else 0
        a=(4*c<p); b=(4*j<q-1)
        r=run(q,p,1); n+=1
        if not r[0] or r[2]!=a or a!=b: bad+=1; print('BAD',q,p,r,a,b)
print(n,'cases, bad',bad); print(6,19,2,run(6,19,2)[::2])
