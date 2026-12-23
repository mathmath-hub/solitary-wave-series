"""Rational sequences R_k(chi): same closed system with m=(p-1)/2 replaced by -1/2 (coefficients of P^{-1/2},
expanded with a u^2 dominant). Claim: residue_k = R_k mod p for k<p, chi=(-1/p)."""
import sys
from fractions import Fraction as F
from universal_modp import curve,crest
def mul(f,g):
    K=len(f);r=[F(0)]*K
    for i,x in enumerate(f):
        if x:
            for j in range(K-i): r[i+j]+=x*g[j]
    return r
def powr(f,e):  # f[0]=1
    K=len(f);r=[F(0)]*K;r[0]=F(1)
    for n in range(1,K): r[n]=sum(((e*k-(n-k))*f[k]*r[n-k] for k in range(1,n+1)),F(0))/n
    return r
def R(chi,K):
    one=[F(1)]+[F(0)]*(K-1); sh=lambda f:[F(0)]+f[:-1]
    a,b,c=one[:],[F(0)]*K,[F(0)]*K
    def ipow(f,n):
        r=one[:]
        for _ in range(n): r=mul(r,f)
        return r
    for _ in range(K):
        B=[one]; C=[one]
        for i in range(K): B.append(mul(B[-1],[2*x for x in b])); C.append(mul(C[-1],c))
        def co(d):           # coefficient of u^d, d=-1,-2,-3
            r=[F(0)]*K
            for k in range(K):
                for l in range(K-k):
                    # 2i+4j+k=d, i=-1/2-j-k-l  => 2j=d+1+k+2l
                    t=d+1+k+2*l
                    if t<0 or t%2: continue
                    j=t//2;n=j+k+l
                    f=F(1)
                    for s in range(n): f*=F(-1,2)-s
                    for nn in (j,k,l):
                        for s in range(2,nn+1): f/=s
                    if k+3*l>=K: continue
                    pa=powr(a,F(-1,2)-n)
                    r=[x+(-1)**j*f*y for x,y in zip(r,mul(mul(pa,B[k]),C[l]))]
            return r
        h,k1,k2=co(-1),co(-2),co(-3)
        n=([x+y for x,y in zip(one,sh([p-q for p,q in zip(h,one)]))],sh([-x-(chi if i==0 else 0) for i,x in enumerate(k1)]),sh(k2))
        if n==(a,b,c): break
        a,b,c=n
    z=[F(1)]+[F(0)]*(K-1)
    for n in range(1,K):
        z2=mul(z,z);v=[x-y+2*q+r for x,y,q,r in zip(mul(a,z2),mul(z2,z2),mul(b,z),c)]
        z[n]=v[n]/2
    return z,a,b,c
if __name__=="__main__":
    K=9;Rs={s:R(s,K)[0] for s in (1,-1)}
    for s in Rs: print("chi",s,*Rs[s])
    for p in (5,7,11,13,17,19,23):
        s=1 if p%4==1 else -1; k=min(K,p)
        a=crest(curve(p,3,k),p,k); b=[x.numerator*pow(x.denominator,-1,p)%p for x in Rs[s][:k]]
        print(p,a==b,a)
