"""Second program, written independently of the others in this folder.
(A) beta-FPU: solves c^2 r''=(shift-2+shift^-1)(r+r^3) directly in odd powers of sech (no phase curve, no series of 1/sinh^2)
(B) R_k from a literal Laurent expansion of P^{-1/2}   (C) residues of (A) against 24^k R_k (Corollary 5)
(D) Theorem 2, by iterating the derivation d^{p-1} on the curve
Usage: python second_residues.py 24"""
import sys
from fractions import Fraction as F
from math import factorial as f
from flint import fmpq,fmpq_poly
N=int(sys.argv[1])
def d2(P):                                  # (s^j)''=j^2 s^j - j(j+1) s^{j+2}
    c=P.coeffs(); o=[fmpq(0)]*(len(c)+2)
    for j,x in enumerate(c):
        if x: o[j]+=j*j*x; o[j+2]-=j*(j+1)*x
    return fmpq_poly(o)
def anti2(P):                               # inverse of d2 (no constant term)
    c=P.coeffs(); n=len(c); o=[fmpq(0)]*max(n,1); carry=[fmpq(0)]*(n+3)
    assert not c or c[0]==0
    for j in range(1,n):
        o[j]=(c[j]-carry[j])/(j*j); carry[j+2]-=j*(j+1)*o[j]
    assert carry[n]==0 and carry[n+1]==0; return fmpq_poly(o)
Z=fmpq_poly([0]); G=[fmpq_poly([0,1])]; sq=[G[0]*G[0]]; cu=[sq[0]*G[0]]
c2=[fmpq(2,f(2*k+2)) for k in range(N+3)]     # 4sinh^2(e/2)/e^2
DG=[[G[0]]]; DC=[[cu[0]]]                    # DG[n][k]=d^{2k} G_n
def der(T,n,k):
    while len(T[n])<=k: T[n].append(d2(T[n][-1]))
    return T[n][k]
for n in range(1,N+1):
    # coefficient of x^{n+1}: Σ c2_j G''_{i} = Σ_k 2/(2k)! d^{2k}G_i + (1/6)Σ 2/(2k)! d^{2k}(G^3)_i
    s3=sum((sq[i]*G[n-i] for i in range(1,n)),Z)+sum((G[i]*G[n-i] for i in range(1,n)),Z)*G[0]   # (G^3)_n without the terms with G_n
    R=Z
    for i in range(n): 
        k=n+1-i; R+=c2[k]*der(DG,i,1)-fmpq(2,f(2*k+2))*der(DG,i,k+1)
        k=n+1-i; R-=fmpq(2,f(2*k))*der(DC,i,k)/6
    R-=d2(s3)/6
    # rest: (1/12)(G_n''-G_n'''')-(1/6)(3 s^2 G_n)''= -R  -> (1/12)(G_n-G_n''-6 s^2 G_n)=-anti2(R)
    T=-12*anti2(R); c=T.coeffs(); g=[fmpq(0)]*(len(c)+2)
    # (1-j^2)g_j+[(j-2)(j-1)-6]g_{j-2}=T_j
    top=len(c)-1
    for j in range(top,2,-1):
        if j%2==0:
            assert c[j]==0; continue
        g[j-2]=(c[j]-(1-j*j)*g[j])/((j-2)*(j-1)-6)
    assert not c or (c[0]==0 and (len(c)<2 or c[1]==0))
    Gn=fmpq_poly(g); assert Gn-d2(Gn)-6*fmpq_poly([0,0,1])*Gn==T
    G.append(Gn); DG.append([Gn]); C=s3+3*sq[0]*Gn; DC.append([C])
    sq.append(sum((G[i]*G[n-i] for i in range(n+1)),Z))
z=[g(fmpq(1)) for g in G]; print('crest',*z[:6])
# (B)
def Rk(chi,K):
    def mul(A,B):
        r={}
        for (i,u),x in A.items():
            for (j,v),y in B.items():
                if i+j<K and u+v<=0+2*K: 
                    q=(i+j,u+v); r[q]=r.get(q,0)+x*y
        return r
    a=[F(1)]+[F(0)]*(K-1); b=[F(0)]*K; c=[F(0)]*K
    for _ in range(K+1):
        X={(i,0):a[i] for i in range(1,K) if a[i]}; X[0,2]=F(-1)
        for i in range(K):
            if b[i]: X[i,-1]=2*b[i]
            if c[i]: X[i,-2]=c[i]
        S={(0,0):F(1)}; pw={(0,0):F(1)}; co=F(1)
        for n in range(1,2*K+1):
            pw=mul(pw,X); co*=(F(-1,2)-(n-1))/n
            # only the exponents 0,-1,-2 of u are used
            for q,x in pw.items(): S[q]=S.get(q,0)+co*x
        g=lambda e:[S.get((i,e),F(0)) for i in range(K)]
        h,k1,k2=g(0),g(-1),g(-2)
        a=[F(1)]+[(h[i-1]-(i==1)) for i in range(1,K)]
        b=[F(0)]+[-(k1[i-1]+(chi if i==1 else 0)) for i in range(1,K)]
        c=[F(0)]+[k2[i-1] for i in range(1,K)]
    U=[F(1)]+[F(0)]*(K-1)
    m=lambda p,q:[sum(p[i]*q[n-i] for i in range(n+1)) for n in range(K)]
    for n in range(1,K):
        U2=m(U,U); U[n]+=(m(a,U2)[n]-m(U2,U2)[n]+2*m(b,U)[n]+c[n])/2
    return U
K=7; RR={s:Rk(s,K) for s in(1,-1)}
for s in RR: print('chi',s,*RR[s])
md=lambda x,p:int(x.p)*pow(int(x.q),-1,p)%p
def v(x,p):
    if x==0: return 10**9
    a,n,d=0,int(x.p),int(x.q)
    while n%p==0:n//=p;a+=1
    while d%p==0:d//=p;a-=1
    return a
for p in (5,7,11,13,17,19,23,29,31,37):
    m=(p-1)//2; s=1 if p%4==1 else -1; ks=range(min(p,K,N//(m-1)+1)); 
    got=[md(z[k*(m-1)]*p**k,p) for k in ks]; pr=[24**k*RR[s][k].numerator*pow(RR[s][k].denominator,-1,p)%p for k in ks]
    print(p,got==pr,got,'bound',all(v(z[n],p)*(m-1)>=-n for n in range(1,N+1)))
# (D) Theorem 2: d^{p-1}u by iteration on the curve, H=u^2/2-u d^{p-1}u+d^{p-1}(u^2)/2, up to tau^{K-1}
def thm2(p,K):
    m=(p-1)//2; L=6*p*K
    add=lambda A,B,c:{q:x for q in set(A)|set(B) if (x:=(A.get(q,0)+c*B.get(q,0))%p)}
    def mul(A,B):
        r={}
        for (i,u),x in A.items():
            for (j,w),y in B.items():
                if i+j<K: r[i+j,u+w]=(r.get((i+j,u+w),0)+x*y)%p
        return {q:x for q,x in r.items() if x}
    dd=lambda A:{(i,u-1):x*u%p for (i,u),x in A.items() if x*u%p}
    P={(0,2):1,(0,4):p-1}; h2=(p+1)//2
    def D(f,k):
        for _ in range(k): g=dd(f); f=add(mul(dd(g),P),mul(g,dd(P)),h2)
        return f
    for _ in range(K):
        H=add(add({(0,2):h2},mul({(0,1):1},D({(0,1):1},m)),-1),D({(0,2):1},m),h2)
        P=add({(0,2):1,(0,4):p-1},{(i+1,u):x for (i,u),x in H.items() if i+1<K},-2)
    # split P into a u^2-u^4+2bu+c with coefficients in w=u^p
    ab={2:{},1:{},0:{}}; 
    for (i,u),x in P.items():
        if (i,u)==(0,4): continue
        assert u%p in(0,1,2),(i,u); ab[u%p][i,u//p]=x
    # right side, with w as a separate variable
    def mul3(A,B):
        r={}
        for (i,w,u),x in A.items():
            for (j,w2,u2),y in B.items():
                if i+j<K: q=(i+j,w+w2,u+u2); r[q]=(r.get(q,0)+x*y)%p
        return {q:x for q,x in r.items() if x}
    PP={(i,w,e):x for e in ab for (i,w),x in ab[e].items()}; PP[0,0,4]=p-1
    M={(0,0,0):1}
    for _ in range(m): M=mul3(M,PP)
    co=lambda e:{(i,w):x for (i,w,u),x in M.items() if u==e}
    chi=(-1)**m; sh=lambda A:{(i+1,w):x for (i,w),x in A.items() if i+1<K}
    a=add({(0,0):1},sh(add(co(p-1),{(0,0):1},-1)),1); b2=add({},sh(add(co(p-2),{(0,1):1},chi)),-2); c=sh(co(p-3))
    return a==ab[2] and b2==ab[1] and c==ab[0]
for p,K2 in((5,6),(7,5),(11,4),(13,4),(17,3)): print('Theorem 2',p,K2,thm2(p,K2),flush=True)
