# formal solution s=Σ_{n>=0} e^{2(n+1)} S_n, S_n polynomial in S=sech²(ξ/2), of (T-β)s=β(sTs+T(s²)/2); exact rationals
from fractions import Fraction as Fr
from math import comb
def bern(n):
    B=[Fr(0)]*(n+1); B[0]=Fr(1)
    for m in range(1,n+1): B[m]=-sum(comb(m+1,k)*B[k] for k in range(m))/(m+1)
    return B
def fact(n):
    r=1
    for i in range(2,n+1): r*=i
    return r
def series(P):
    N=P+3; Be=bern(2*N+2); t=[Fr(2**(2*n))*Be[2*n]/fact(2*n) for n in range(N+1)]        # z coth z=Σ t_n z^{2n}
    # symbol: ∂→ik/..., z²=-ε²∂². T=Σ t_n(-1)^n ε^{2n}∂^{2n}; β=ε cot ε=Σ t_n(-1)^n ε^{2n}
    T=[t[n]*(-1)**n for n in range(N+1)]; b=T
    add=lambda a,c,f=1:{m:a.get(m,0)+f*c.get(m,0) for m in set(a)|set(c)}
    def mul(a,c):
        r={}
        for i,x in a.items():
            for j,y in c.items(): r[i+j]=r.get(i+j,0)+x*y
        return r
    def d2(a):
        r={}
        for m,x in a.items(): r[m]=r.get(m,0)+m*m*x; r[m+1]=r.get(m+1,0)-m*(m+Fr(1,2))*x
        return r
    def powd(a,n):
        for _ in range(n): a=d2(a)
        return a
    S=[]
    for n in range(P+1):
        # order ε^{2n+4}: Σ_{j>=1}(T_j∂^{2j}-b_j)S_{n+1-j} = Σ β_l [S_a T_j S_c + T_j(S_aS_c)/2], a+c+j+l=n ; unknown S_n: T_1(∂²-1)S_n - (β_0)(3/2)*2 S_0S_n
        R={}
        Sx=S+[{}]
        for l in range(n+1):
            for a in range(n+1-l):
                for c in range(n+1-l-a):
                    j=n-l-a-c
                    if a==n or c==n:
                        if n>0: continue
                    if a>=len(S) or c>=len(S): continue
                    R=add(R,mul(S[a],powd(S[c],j)),b[l]*T[j]); R=add(R,powd(mul(S[a],S[c]),j),b[l]*T[j]/2)
        for j in range(2,n+2):
            q=S[n+1-j]; R=add(R,add(powd(q,j),q,-1),-T[j])
        if n==0: S.append({1:Fr(1,3)}); continue
        # solve T1(∂²-1)u - 3 S0 u = R, T1=-1/3: (1-∂²)u/3 - S u=R, S0=S/3
        # on S^m: (1-m²)/3 S^m + m(m+1/2)/3 S^{m+1} - S^{m+1}
        u={}; R=dict(R); top=max(m for m in R if R[m]!=0)
        for m in range(top-1,0,-1):
            cf=m*(m+Fr(1,2))/3-1; assert cf!=0
            u[m]=R.get(m+1,0)/cf; R[m+1]=0; R[m]=R.get(m,0)-Fr(1-m*m,3)*u[m]
        assert all(v==0 for v in R.values()),R; S.append(u)
    return S
if __name__=='__main__':
    S=series(5)
    print([sum(s.values()) for s in S])   # α: 1/3, 5/36,...
