"""Label (A), h_1 fixed: compares the Borel sum of the series of b with a direct solution. Not part of the proof."""
import sys,numpy as np; from flint import arb,arb_poly,arb_mat,ctx
from mpmath import mp,mpf,pade,factorial,quad,polyval,exp as mexp
Ts=sys.argv[1]; J=int(sys.argv[2]); N=int(sys.argv[3]); ctx.dps=80; T=arb(Ts)
h1=arb(2)/3/T.sinh(); q=(-2*T).exp(); b0=(1-24*sum((n*q**n/(1-q**n) for n in range(1,300)),arb(0)))/3
h=[[arb(0)]+[(arb(2)/3*n/(n*T).sinh()).mid() for n in range(1,N+1)]]; b=[b0.mid()]; k=[(6*sum((x*x for x in h[0]),arb(0))).mid()]
f=[arb(1)]
for i in range(1,2*J+6): f.append(f[-1]*i)
Z=arb(0); n2=[[arb(n)**(2*i) if i else arb(1) for n in range(N+1)] for i in range(J+3)]
def pr(a,b_,odd=0):
    s=-1 if odd else 1
    c=arb_poly([s*x for x in a[:0:-1]]+a)*arb_poly([s*x for x in b_[:0:-1]]+b_); return [c[2*N+i].mid() for i in range(N+1)]
add=lambda a,b_,w=1:[(x+w*y).mid() for x,y in zip(a,b_)]; z0=lambda:[Z]*(N+1)
C=[];S=[];D=[];Q=[];SC=[];SQ=[];beta=[arb(1),b[0]]
def lin(j,fac): # Σ_i n^{2i}/fac h_{j-i}
    r=z0()
    for i in range(j+1):
        if j-i<len(h): r=[(x+n2[i][n]/fac(i)*h[j-i][n]).mid() for n,x in enumerate(r)]
    return r
def order(j):   # C_j,S_j,(D/ε)_j, order j of the products (the unknown order j enters as 0)
    C[j:]=[lin(j,lambda i:f[2*i])];S[j:]=[lin(j,lambda i:f[2*i+1])]; D[j:]=[[ (x*n).mid() for n,x in enumerate(S[j])]]
    c=z0()
    for i in range(j+1): c=add(c,pr(C[i],C[j-i]))
    for i in range(j): c=add(c,pr(D[i],D[j-1-i],1),-1)   # d²=-(D*D)ε²
    Q[j:]=[c]; c=z0()
    for i in range(j+1): c=add(c,pr(S[i],C[j-i]))
    SC[j:]=[c]; c=z0()
    for i in range(j+1): c=add(c,pr(S[i],Q[j-i]))
    SQ[j:]=[c]
g=lambda a,i:a[i] if 0<=i<len(a) else None
def res(j):
    r=z0()
    # 2G n² h: G=Σ z^{2i}(2i+2)/(2i+3)!
    for i in range(j+1):
        if j-i<len(h): r=[(x+2*n2[i+1][n]*(2*i+2)/f[2*i+3]*h[j-i][n]).mid() for n,x in enumerate(r)]
    for i in range(j+1):
        if i<len(b): r=add(r,S[j-i],-2*b[i])
    r=add(r,Q[j]); r=add(r,SC[j],-4)
    for i in range(j):
        if i<len(b): r=add(r,SC[j-1-i],-4*b[i])
    if j>=1: r=add(r,SQ[j-1],-2)
    for i in range(j-1):
        if i<len(b): r=add(r,SQ[j-2-i],-2*b[i])
    for i in range(j): 
        if i<len(k): r=add(r,C[j-1-i],2*k[i])
    for i in range(j-1): r=add(r,Q[j-2-i],k[i])
    if j<len(k): r[0]=r[0]+k[j]
    return r
s0=h[0]; G=lambda m:s0[abs(m)] if abs(m)<=N else Z
M=arb_mat(N+1,N+1,[ (arb(1) if n==0 else Z) if c==0 else (-2*s0[n] if c==1 else ((2*(arb(n*n)/3-b[0]) if n==c else Z)-6*(G(n-c)+G(n+c)))) for n in range(N+1) for c in range(N+1)])
I=M.inv(); I=arb_mat(N+1,N+1,[e.mid() for e in I.entries()])
order(0); print('residual of order 0',max(abs(float(x)) for x in res(0)))
for j in range(1,J+1):
    order(j); r=res(j); v=I*arb_mat(N+1,1,[-x for x in r]); k.append(v[0,0].mid()); b.append(v[1,0].mid()); h.append([Z,Z]+[v[i,0].mid() for i in range(2,N+1)]); order(j)
mp.dps=60; bs=[mpf(x.str(50,radius=False)) for x in b]
from box import newton,start
def bor(e,m):
    a=[bs[j]/factorial(2*j) for j in range(2*m+1)]; mp.dps=150; p,q=pade(a,m,m); mp.dps=30; P,Qq=p[::-1],q[::-1]
    return quad(lambda u:mexp(-u)*polyval(P,(u*e)**2)/polyval(Qq,(u*e)**2),[0,1,3,7,15,30,60])
for es in sys.argv[4].split(','):
    e=float(es); NN=40; H1=2/3/np.sinh(float(Ts)); x=start(H1,NN);p=0
    for q_ in np.linspace(0,1,21)[1:]: x=x*np.r_[1,1,np.exp(np.arange(2,NN+1)*(q_-p)*e)];p=q_; x,ok=newton(q_*e,H1,x,NN,True)
    d=x[1].real; m=J//2; tr=min(abs(float(sum(bs[i]*mpf(es)**(2*i) for i in range(t+1)))-d) for t in range(J+1))
    print('T',Ts,'ε',es,'b direct',d,ok,'Borel error %.1e, with fewer terms %.1e'%(abs(float(bor(mpf(es),m))-d),abs(float(bor(mpf(es),m-3))-d)),'best truncation %.1e'%tr,flush=True)
