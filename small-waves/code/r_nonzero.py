r"""Part of the PROOF of Theorem 2: R = -Q(y1)/(2 y1) is not zero (Section 4 of the paper).
Everything is done in ball arithmetic (Arb through python-flint).
Usage: python r_nonzero.py [M] [precision in bits]     (defaults 3000 2600; about 20 seconds)
"""
import sys
from flint import arb, ctx, arb_poly
M=int(sys.argv[1]) if len(sys.argv)>1 else 3000
ctx.prec=int(sys.argv[2]) if len(sys.argv)>2 else 2600
U=lambda x: arb(x.abs_upper())
def ball(r): return arb(0,U(r))
def top(xs):
    b=arb(0)
    for x in xs:
        x=U(x)
        if not x<b: b=x.max(b)
    return U(b)
f=lambda y:y.sin()-y*y.cos()
lo,hi=arb(449)/100,arb(450)/100
assert lo>arb.pi() and hi<3*arb.pi()/2 and f(lo)>0 and f(hi)<0
for _ in range(ctx.prec-20):
    mid=arb(((lo+hi)/2).mid())
    if f(mid)>0: lo=mid
    elif f(mid)<0: hi=mid
    else: break
y=lo.union(hi); print('y1',y.str(20))
K=200; y2=y*y
co=[arb(1)]; si=[arb(1)]
for k in range(1,K+1):
    co.append(-co[-1]*y2/((2*k-1)*(2*k))); si.append(-si[-1]*y2/((2*k)*(2*k+1)))
cut=U(2*co[K].abs_upper()); assert y2/((2*K+1)*(2*K+2))<arb(1)/2
Cc=U(y.cosh()); Cs=U(y.sinh()/y); Cd=U(y.sinh())
l=[2*(si[k]-co[k]) for k in range(1,K+1)]          # L(x)=2(sin p/p-cos p)=x^2 Σ l_j z^j, z=x^2
kk=[arb(0)]*K; acc=ball(4*cut)
for j in range(K-1,-1,-1):
    kk[j]=-acc; acc=acc+l[j]
assert acc.contains(arb(0))
kP=arb_poly(kk); hP=arb_poly([1])
hs=[1/kk[0]]
for n in range(1,K):
    hs.append(-sum((kk[i]*hs[n-i] for i in range(1,n+1)),arb(0))/kk[0])
r=(kP*arb_poly(hs)).coeffs(); r[0]-=1
hn=U(sum((U(a) for a in hs),arb(0)))
rn=U(sum((U(a) for a in r),arb(0))+8*cut*hn); assert rn<arb(1)/2
H1=U(hn/(1-rn)); htail=U(hn*rn/(1-rn)); print('||h||_1<=',H1.str(8),' remainder',htail.str(5))
fac=[arb(1)]*(M+4)
for i in range(1,M+4): fac[i]=fac[i-1]*i
Z=arb(0); N=M+3
G=[Z]*N;c=[Z]*N;s=[Z]*N;d=[Z]*N;e=[Z]*N
rc=[Z]*N;rs=[Z]*N;rd=[Z]*N;re=[Z]*N
Q=[Z]*N; gm=arb(0)
def fill(m):
    k=min(K,m//2-1)
    g=[G[m-2*j] for j in range(k+1)]
    tl=ball(cut*gm*2) if m//2-1>K else Z
    c[m]=sum((co[j]*g[j] for j in range(k+1)),Z)+tl
    s[m]=sum((si[j]*g[j] for j in range(k+1)),Z)+tl
    rc[m]=c[m]*fac[m-1]; rs[m]=s[m]*fac[m-1]
    d[m+1]=-y*s[m]; rd[m+1]=d[m+1]*fac[m]          # sin p = p*(sin p/p)
def dot(a,b,i0,i1,m): return sum(map(arb.__mul__,a[i0:i1+1:2],b[m-i0:m-i1-1 if m-i1-1>=0 else None:-2]),Z)
G[2]=-arb(4)/3*y; gm=U(G[2]); fill(2)
def quad(m,upto):
    lo_=max(2,m-upto)
    cc=dot(rc,rc,lo_,m-lo_,m)
    sc=dot(rs,rc,lo_,m-lo_,m)
    dd=dot(rd,rd,3,m-3,m) if m>=6 else Z
    return cc,sc,dd
for m in range(4,M+3,2):
    if m==4:
        cc,sc,dd=quad(4,2); re[4]=y*(cc+dd); e[4]=re[4]/fac[3]
        Q[4]=y*(cc+dd-4*sc)/fac[3]
        assert (Q[4]-l[0]*G[2]).contains(arb(0)) ; continue
    cc,sc,dd=quad(m,m-4)
    se=dot(rs,re,2,m-4,m)
    k=min(K-1,m//2-3+1)
    old=sum((l[j]*G[m-2-2*j] for j in range(1,min(K-1,m//2-2)+1)),Z)
    if m//2-2>K-1: old+=ball(4*cut*gm)
    base=y*(cc+dd-4*sc-2*se)/fac[m-1]
    G[m-2]=Z; fill(m-2)
    base+=y*(2*rc[2]*rc[m-2]-4*(rs[2]*rc[m-2]+rs[m-2]*rc[2]))/fac[m-1]
    lin=y*fac[m-3]*(2*rc[2]-4*rs[2]-4*rc[2])/fac[m-1]
    G[m-2]=(base-old)/(l[0]-lin); gm=gm.max(U(G[m-2]))
    fill(m-2)
    Q[m]=base+lin*G[m-2]
    cc,sc,dd=quad(m,m-2); re[m]=y*(cc+dd); e[m]=re[m]/fac[m-1]
Mq=M+2
P=[];acc=Z
for m in range(4,Mq+1,2): acc+=Q[m]; P.append(acc)
print('G_M',G[M].str(12),' partial sum of Q',acc.str(20))
print('g_n:',[(G[2*n]*fac[2*n-1]/y**(2*n-1)).str(15) for n in range(1,5)])
I=40
gmx=top(G)
def T2(a,b,Ab,Bb,J0):
    Am=U(top(a[I+1:]).max(Ab)); Bm=U(top(b[I+1:]).max(Bb)); t=Z
    for i in range(2,I+1):
        J=Mq+1-i-1
        w=fac[i-2]*fac[J-1]/fac[i+J-2]/2 if i>2 else 1/arb(J)/2
        t+=w*(U(a[i])*Bb+U(b[i])*Ab)
    mm=Mq+1
    t+=Am*Bm*2*mm*mm*fac[40]*fac[mm-42]/fac[mm-1]
    return U(y*t)
def step(B):
    near=lambda a: top(a[M-60:M+3])
    Bn=U(B.max(top(G[M-2*K-60:M+1])))
    small=U(4*cut*gmx.max(B))
    bc=U(Cc*Bn+small);bs=U(Cs*Bn+small);bd=U(Cd*Bn+small)
    tcc=T2(c,c,bc,bc,0);tdd=T2(d,d,bd,bd,0);tsc=T2(s,c,bs,bc,0)
    be=U((tcc+tdd).max(near(e)))
    tse=T2(s,e,bs,be,0)
    T=U(tcc+tdd+4*tsc+2*tse)
    PR=top(P[-K-5:]); newB=U(H1*(PR+T)+htail*(top(P)+T))
    return T,newB
B=U(2*H1*top(P[-K-5:]))
T,nb=step(B)
print('assumed bound b',B.str(8),' returned bound',nb.str(8),' tail T',T.str(8))
gam=U(6*y*U(G[2])/(arb(M)*M)*H1); assert gam<arb(1)/2
ok1=bool(nb<B); print('induction closes',ok1)
Qv=acc+ball(T); print('Q0(y1) =',Qv.str(10)); R=-Qv/(2*y); print('R =',R.str(10))
print('Q(y1) in [',Qv.lower().str(6),',',Qv.upper().str(6),']  R in [',R.lower().str(6),',',R.upper().str(6),']')
print('conclusion R != 0:', ok1 and not Qv.contains(arb(0)))
