"""The constant Lambda(B) for water, 0<B<1/3 (numerical check, not part of the proof).
Limit equation (eps=0) near the complex singularity, y=int_0^oo V(z)e^{zt}dz:
  P=1+p, p^=(z coth z+z)V, q^=(z coth z-z)V, u=(ln P+ln Q)/2, w=(ln P-ln Q)/2,
  y=(1-e^{-2u})/2-B w_t e^{-u}.   Linear part: D(z)V=N, D=z coth z-1-B z^2, V~4(1/3-B)z.
Lambda=N(z1), D(z1)=0. Volterra equation: V(z) depends only on V on (0,z)."""
import numpy as np, sys
from scipy.optimize import brentq
def D(z,B): return z/np.tanh(z)-1-B*z*z
def z1(B): return brentq(lambda z:D(z,B)/z**2,1e-3,2/B+5)
def terms(n,h,z,c,st,B,start):
    """fill transforms at index n from earlier values; returns N_n (nonlinear remainder of equation)"""
    V,p,q,zL,zM,g,hh,wt=st
    conv=lambda a,b: h*np.dot(a[1:n],b[n-1:0:-1])
    # nonlinear corrections (z-multiplied) that depend only on earlier values
    cL=-conv(p,zL); cM=-conv(q,zM)          # zL = z p + cL
    ut=(zL+zM)/2
    cg=-conv(g,ut); ch=-2*conv(hh,ut)       # z g=-ut+cg ; z hh=-2ut+ch
    cw=conv(wt,g)
    # y=-hh/2-B(wt+cw), hh=(-2ut+ch)/z, ut=z C y+(cL+cM)/2, wt=z^2 y+(cL-cM)/2
    N=-( (cL+cM)/2/z[n]-ch/2/z[n]-B*((cL-cM)/2+cw) )   # D y = N  with D=C-1-Bz^2
    if start is None: V[n]=N/D(z[n],B)
    else: V[n]=start
    p[n]=(c[n]+z[n])*V[n]; q[n]=(c[n]-z[n])*V[n]
    zL[n]=z[n]*p[n]+cL; zM[n]=z[n]*q[n]+cM
    u=(zL[n]+zM[n])/2; g[n]=(-u+cg)/z[n]; hh[n]=(-2*u+ch)/z[n]; wt[n]=(zL[n]-zM[n])/2
    return N
def run(B,n,k0=None):
    zz=z1(B); h=zz/n; z=np.arange(n+1)*h; c=np.ones(n+1); c[1:]=z[1:]/np.tanh(z[1:])
    st=[np.zeros(n+1) for _ in range(8)]; a=1/3-B
    # start values: V=4a z+b z^3; b by matching the next order, found from the marching defect
    return zz,h,z,c,st,a
def solve(B,n,b,m):
    zz,h,z,c,st,a=run(B,n); N=0
    for j in range(1,n+1):
        s=None if j>m else sum(bi*z[j]**(2*i+1) for i,bi in enumerate(b))
        if j==n:
            st[0][n]=0; N=terms(n,h,z,c,st,B,0.0)
        else: N_=terms(j,h,z,c,st,B,s)
    return zz,N,st[0],z
def series(B,K,dps=40):
    """power-series coefficients of V in z (odd), K terms, by exact convolution of monomials"""
    import mpmath as mp
    mp.mp.dps=dps; B=mp.mpf(B); L=2*K+2
    f=[mp.factorial(i) for i in range(2*L+2)]
    cc=[mp.mpf(0)]*(L+1)
    for j in range(L//2+1): cc[2*j]=mp.bernoulli(2*j)*mp.mpf(4)**j/f[2*j]
    # arrays: coefficient of z^i ; conv z^i * z^j = i!j!/(i+j+1)! z^{i+j+1}
    Z=lambda:[mp.mpf(0)]*(L+3)
    V=Z()
    def mulc(a,sgn): # (z coth z +sgn z) V
        r=Z()
        for i in range(L+1):
            r[i]=sum(a[i-j]*cc[j] for j in range(0,i+1))+(sgn*a[i-1] if i else 0)
        return r
    def full(V,upto):
        p,q=mulc(V,1),mulc(V,-1); zL,zM,g,h,wt=Z(),Z(),Z(),Z(),Z(); R=Z()
        def cv(a,b,i): # coefficient of z^i in a*b
            return sum(a[j]*b[i-1-j]*f[j]*f[i-1-j] for j in range(0,i))/f[i] if i>=1 else mp.mpf(0)
        ut=Z(); cwt=Z()
        for i in range(1,upto+1):
            zL[i]=p[i-1]-cv(p,zL,i); zM[i]=q[i-1]-cv(q,zM,i); ut[i]=(zL[i]+zM[i])/2; wt[i]=(zL[i]-zM[i])/2
            g[i-1]=-ut[i]-cv(g,ut,i); h[i-1]=-2*ut[i]-2*cv(h,ut,i)
        for i in range(upto): R[i]=-h[i]/2-B*(wt[i]+cv(wt,g,i))-V[i]
        return R
    V[1]=4*(mp.mpf(1)/3-B); out=[V[1]]
    for k in range(1,K):
        i=2*k+1; R=full(V,i+4)   # residual coefficient at z^{i+2}
        r0=R[i+2]; V[i]=mp.mpf(1); r1=full(V,i+4)[i+2]; V[i]=-r0/(r1-r0); out.append(V[i])
    return out
if __name__=='__main__':
    Bs=[float(x) for x in sys.argv[1:]] or [0.33,0.3,0.25,0.2,0.15,0.1,0.07,0.05,0.03]
    for B in Bs:
        b=[float(x) for x in series(B,14)]; zz=z1(B); r=[]
        base=max(400,int(60*zz))
        for n in (base,2*base,4*base):
            m=int(min(0.5*zz,0.8)/zz*n)
            zz,N,V,z=solve(B,n,b,m); r.append(N)
        R=[(4*r[1]-r[0])/3,(4*r[2]-r[1])/3]; Vm=V[1:-1]
        print(f'B={B} z1={zz:.4f} Lambda={R[1]:.8g} (prev {R[0]:.8g}) minV={Vm.min():.3g} maxV(z<.9z1)={V[:int(.9*len(V))].max():.3g} signchanges={int((np.diff(np.sign(Vm))!=0).sum())}',flush=True)
