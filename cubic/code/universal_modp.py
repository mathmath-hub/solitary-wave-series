"""Reduced equation mod p: u''=u-(q+1)/2 u^q - tau (u - d^{p-1}u).
Phase curve P(u,tau)=u^2-u^{q+1}-2 tau (u^2/2-J[u]) over F_p[[tau]], and its zero u*(tau) near 1."""
import sys
import numpy as np
def mulT(f,g,p,K):
    r=np.zeros((K,f.shape[1]+g.shape[1]-1),dtype=np.int64)
    for i in range(K):
        if f[i].any():
            for j in range(K-i):
                if g[j].any(): r[i+j]+=np.convolve(f[i],g[j])%p
    r%=p
    nz=np.nonzero(r.any(axis=0))[0]
    return r[:,:(nz[-1]+1 if len(nz) else 1)]
def add(f,g,c,p):
    n=max(f.shape[1],g.shape[1]); r=np.zeros((f.shape[0],n),dtype=np.int64)
    r[:,:f.shape[1]]+=f; r[:,:g.shape[1]]+=c*g; return r%p
def der(f,p): return (f*np.arange(f.shape[1]))[:,1:]%p if f.shape[1]>1 else f*0
def curve(p,q,K):
    h=(p+1)//2;m=(p-1)//2
    P0=np.zeros((K,q+2),dtype=np.int64);P0[0,2]=1;P0[0,q+1]=p-1
    P=P0.copy(); u=np.zeros((K,2),dtype=np.int64);u[0,1]=1
    M=lambda f,g:mulT(f,g,p,K)
    for _ in range(K):
        dP=der(P,p);A=[u]
        for _ in range(m):
            d=der(A[-1],p);A.append(add(M(der(d,p),P),M(d,dP),h,p))
        dA=[der(f,p) for f in A]
        pr=lambda i,j:M(A[i//2],A[j//2]) if i%2==0 else M(M(dA[i//2],dA[j//2]),P)
        J=np.zeros((K,1),dtype=np.int64)
        for i in range(1,m): J=add(J,pr(2*m-i,i),(-1)**(i+1),p)
        J=add(J,pr(m,m),(-1)**(m+1)*h,p)
        R=add(M(u,u)*h%p,J,-1,p)
        T=np.zeros_like(R);T[1:]=R[:-1]
        N=add(P0,T,-2,p)
        if N.shape==P.shape and (N==P).all(): break
        P=N
    return P
def crest(P,p,K):
    # Newton-free: order by order
    dP=int((np.arange(P.shape[1])*P[0]).sum()%p); inv=pow(dP,-1,p)
    z=np.zeros(K,dtype=object);z[0]=1
    def ev(z):
        r=[0]*K
        for c in range(P.shape[1]-1,-1,-1):
            s=[0]*K
            for i in range(K):
                if r[i]:
                    for j in range(K-i): s[i+j]=(s[i+j]+r[i]*z[j])%p
            r=[(s[i]+int(P[i,c]))%p for i in range(K)]
        return r
    for k in range(1,K):
        z[k]=(-ev(z)[k]*inv)%p
    return [int(x) for x in z]
if __name__=="__main__":
    q=int(sys.argv[1]);K=int(sys.argv[2])
    for p in map(int,sys.argv[3].split(',')):
        P=curve(p,q,K)
        print("q",q,"p",p)
        if len(sys.argv)>4:
            for k in range(K): print("  tau^%d"%k,{c:int(x) for c,x in enumerate(P[k]) if x})
        print("   crest",crest(P,p,K),flush=True)
