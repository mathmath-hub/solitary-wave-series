"""Check: P=(1-t)u^2-u^4-2 t chi w u + t([P^m]_{p-3}-2[P^m]_{p-2}u+[P^m]_{p-1}u^2), w=u^p treated as a constant."""
import sys
from universal_modp import curve
import numpy as np
from math import comb,factorial
def solve(p,K):
    m=(p-1)//2;chi=(-1)**m%p
    W=K+2   # w-degree cut
    Z=lambda:np.zeros((K,2*W),dtype=np.int64)
    def mul(f,g):
        r=np.zeros((K,2*W),dtype=np.int64)
        for i,j in zip(*np.nonzero(f)):
            r[i:,j:]=(r[i:,j:]+f[i,j]*g[:K-i,:2*W-j])%p
        return r
    one=Z();one[0,0]=1
    def sh(f): r=Z();r[1:]=f[:-1];return r
    a,b,c=one.copy(),Z(),Z()       # P=a u^2-u^4+2b u+c
    w=Z();w[0,1]=1
    for _ in range(K):
        pw=lambda f:[one]+[None]*m
        def pows(f):
            L=[one]
            for _ in range(m): L.append(mul(L[-1],f))
            return L
        A,B,C=pows(a),pows(2*b%p),pows(c)
        def co(d):
            r=Z()
            for i in range(m+1):          # u^2
                for j in range(m+1-i):    # -u^4
                    for k in range(m+1-i-j):
                        if 2*i+4*j+k==d:
                            l=m-i-j-k
                            M=factorial(m)//(factorial(i)*factorial(j)*factorial(k)*factorial(l))*(-1)**j
                            r=(r+M%p*mul(mul(A[i],B[k]),C[l]))%p
            return r
        h,k1,k2=co(p-1),co(p-2),co(p-3)
        a=(one+sh((h-one)%p))%p; b=sh((-k1-chi*w)%p); c=sh(k2)
    return a,b,c
if __name__=="__main__":
    K=int(sys.argv[1])
    for p in map(int,sys.argv[2].split(',')):
        P=curve(p,3,K);a,b,c=solve(p,K)
        Q=np.zeros((K,p*(2*K+4)+5),dtype=np.int64);Q[0,4]-=1
        for i in range(K):
            for j in range(a.shape[1]):
                for e,f in ((2,a),(1,2*b),(0,c)):
                    if f[i,j]%p: Q[i,p*j+e]+=f[i,j]
        Q%=p; n=P.shape[1]
        print(p,"match:",(Q[:,:n]==P).all() and not Q[:,n:].any(),flush=True)
