"""Exact rational phase curve of the lattice wave c^2 r''=(shift-2+shift^-1)(r+r^q), q=3 is beta-FPU.
x=eps^2, r=const*x^{1/(q-1)}*G(xi), G''=G+12 sum e_k x^{k-1}(d^{2k}-1)G-(q+1)/2 E(eps) G^q.
Prints v_p of the phase curve, the crest value, and compares the residues with the universal ones."""
import sys
from flint import fmpq,fmpq_poly
from universal_modp import curve,crest
def main(q,N,ps):
    K=N+3
    # E(z)= z^2/(4 sinh^2(z/2)) in powers of z^2
    f=[];t=fmpq(1)
    for k in range(K+1):
        f.append(t); t/=4*(2*k+2)*(2*k+3)
    e=(fmpq_poly(f).inv_series_trunc(K+1) if hasattr(fmpq_poly,'inv_series_trunc') else None)
    if e is None:
        g=[fmpq(1)]
        for n in range(1,K+1): g.append(-sum((f[i]*g[n-i] for i in range(1,n+1)),fmpq(0)))
        e=[sum((g[i]*g[n-i] for i in range(n+1)),fmpq(0)) for n in range(K+1)]
    else: e=[(e*e)[i] for i in range(K+1)]
    assert e[1]==fmpq(-1,12)
    half=fmpq(1,2);X=fmpq_poly([0,1]);Gq=X**q
    P=[X**2-X**(q+1)]
    A=[[X]]                      # A[k][n]: coefficient of x^n in d^{2k}G
    D2=lambda h,Pi:h.derivative().derivative()*Pi+h.derivative()*Pi.derivative()*half
    for n in range(1,N+1):
        # fill A[k][j], j<=n-1, k<=n+1
        for k in range(1,n+2):
            if len(A)<=k:A.append([])
            for j in range(len(A[k]),min(n,n-k+2)):
                s=fmpq_poly([0])
                for i in range(j+1): s+=D2(A[k-1][j-i],P[i]) if j-i<len(A[k-1]) else 0
                A[k].append(s)
        rhs=-fmpq(q+1,2)*e[n]*Gq
        for k in range(2,n+2):
            j=n-(k-1)
            rhs+=12*e[k]*A[k][j]
            if j==0: rhs-=12*e[k]*X
        P.append(2*rhs.integral())
    # crest
    d0=P[0].derivative()(fmpq(1)); z=[fmpq(1)]
    for n in range(1,N+1):
        z.append(fmpq(0)); zz=fmpq_poly(z); s=fmpq(0)
        for i in range(n+1):
            r=fmpq_poly([0])
            for c in range(P[i].degree(),-1,-1): r=(r*zz).truncate(n-i+1)+P[i][c] if hasattr(r,'truncate') else fmpq_poly((r*zz).coeffs()[:n-i+1])+P[i][c]
            s+=r[n-i]
        z[n]=-s/d0
    print("q",q,"crest",z[:5])
    def v(x,p):
        if x==0:return 10**6
        a=0;n,d=int(x.p),int(x.q)
        while n%p==0:n//=p;a+=1
        while d%p==0:d//=p;a-=1
        return a
    for p in ps:
        m=(p-1)//2
        cv=min((v(P[n][c],p)+fmpq(n,m-1)) for n in range(1,N+1) for c in range(P[n].degree()+1) if P[n][c]!=0)
        zv=min(v(z[n],p)+fmpq(n,m-1) for n in range(1,N+1) if z[n]!=0)
        kk=N//(m-1); U=crest(curve(p,q,kk+1),p,kk+1)
        got=[]
        for k in range(kk+1):
            y=z[k*(m-1)]*p**k; got.append(int(y.p)*pow(int(y.q),-1,p)%p if v(y,p)>=0 else None)
        print(" p",p,"min(v+n/(m-1)): curve",cv,"crest",zv," residues",got,"predicted",[24**k*U[k]%p for k in range(kk+1)],flush=True)
if __name__=="__main__": main(int(sys.argv[1]),int(sys.argv[2]),[int(s) for s in sys.argv[3].split(',')])
