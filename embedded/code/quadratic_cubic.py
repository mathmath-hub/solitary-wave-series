"""Solves the modified equation for lambda(eps), case (Q), and compares eps^2 e^{pi k0} lambda with 2 Lambda sin(alpha k0).
Not part of a proof. f(u)=u^2+2 gamma u^3 with gamma=-g/2. P=(eps^2+z^2)(1-z^2) ("ode"), or the nonlocal
symbol P=[D(z)-D(i eps)]/(1/3-B), D=z coth z-1-B z^2."""
import numpy as np, sys
from scipy.optimize import brentq
def models(name,B=0.2):
    if name=='ode':
        P=lambda e,z:(e*e+z*z)*(1-z*z)
        d=[0,1,-1]                                  # coefficients of z^{2j} in D
        return P,d,1.0,-2.0
    a=1/3-B
    zc=lambda z: np.where(abs(z)<1e-8,1.0,z/np.tanh(np.where(abs(z)<1e-8,1,z)))
    D=lambda z:(zc(z)-1-B*z*z)/a
    P=lambda e,z: D(z)-((e/np.tan(e))-1+B*e*e)/a
    z1=brentq(D,0.5,50); h=1e-5
    from mpmath import bernoulli,factorial,mpf
    d=[0]+[mpf(4)**j*bernoulli(2*j)/factorial(2*j)/a for j in range(1,420)]; d[1]-=B/mpf(a)
    return P,d,z1,(D(z1+h)-D(z1-h))/(2*h)
def Lam(d,z1,Dp,g,J=160):
    """D W=2|γ| W*W*W, W=Σ w_j z^{2j}. (z^n/n! convolved with z^m/m! is z^{n+m+1}/(n+m+1)!)"""
    from mpmath import mp,mpf,factorial as F
    mp.dps=60; k3=2*mpf(abs(g)); z1=mpf(z1)
    d=[mpf(x)*z1**(2*i) for i,x in enumerate(d)]        # z=z1 s; W*W*W is multiplied by z1^2
    k3*=z1**2
    W=[1/mp.sqrt(mpf(abs(g)))]
    fa=[F(n) for n in range(2*J+5)]
    # q=W*W: q_m s^{2m+1}
    def q(m,W): return sum(W[i]*W[m-i]*fa[2*i]*fa[2*(m-i)] for i in range(m+1) if i<len(W) and m-i<len(W))/fa[2*m+1]
    Q=[q(0,W)]
    for j in range(1,J):
        # coefficient of s^{2j+2}
        lin=sum(d[i]*W[j+1-i] for i in range(2,min(len(d),j+2)))
        # part without W_j
        W.append(mpf(0)); qj=q(j,W)
        T=sum(W[i]*(Q[j-i] if i else qj)*fa[2*i]*fa[2*(j-i)+1] for i in range(j+1))/fa[2*j+2]
        coef=d[1]-k3*3*W[0]**2/((2*j+1)*(2*j+2))
        W[j]=(k3*T-lin)/coef; Q.append(q(j,W))
    s=[W[j] for j in range(J)]
    r=[-x*mpf(Dp)*z1/2 for x in s]                       # -> Λ
    L=lambda n:r[n]
    n=J//4; t=[L(n),L(2*n),L(4*n-1)]
    ra=[2*t[1]-t[0],2*t[2]-t[1]]
    return float((4*ra[1]-ra[0])/3),min(W)>0
def lam(P,z1,e,g,h=0.05,kmax=22.):
    k0=brentq(lambda z:float(P(e,np.float64(z))),z1*0.7,z1*1.3)/e
    n=int(kmax/h); k=(np.arange(-n,n+1))*h
    if min(abs(k-k0))<1e-3*h*10: h*=1.013; k=np.arange(-n,n+1)*h
    al=np.arccosh(1/np.sqrt(1+9*g)); rho=1/np.sqrt(-g)
    with np.errstate(all='ignore'): u=rho*np.sin(al*k)/np.sinh(np.pi*k)
    u[n]=rho*al/np.pi
    Pk=P(e,e*k)/e**2
    chi=(np.exp(-(k-k0)**2)+np.exp(-(k+k0)**2))/(1+np.exp(-4*k0**2))
    idx=(np.arange(2*n+1)[:,None]-np.arange(2*n+1)[None,:])+n; ok=(idx>=0)&(idx<=2*n); idx=np.where(ok,idx,0)
    M=lambda v:np.where(ok,v[idx],0)*h
    # value at k0 by band-limited interpolation (the wave is localised in |xi|<pi/h)
    ip=np.sinc((k0-k)/h)
    def NJ(u):
        U=M(u); u2=U@u; return u2+2*g*(U@u2), 2*U+6*g*M(u2)
    for it in range(12):
        N,J=NJ(u); R=Pk*u-N+(ip@N)*chi
        A=np.diag(Pk)-J+np.outer(chi,ip@J)
        A=A[n:,n:]+np.hstack([np.zeros((n+1,1)),A[n:,:n][:,::-1]])  # restriction to even functions
        du=np.linalg.solve(A,-R[n:]); u=u+np.concatenate([du[:0:-1],du])
        if max(abs(du))<1e-14: break
    N,_=NJ(u); return ip@N,k0,al
if __name__=='__main__':
    for name in ('ode','nonlocal'):
        P,d,z1,Dp=models(name)
        for g in ((-0.1,-0.105) if name=="ode" else ()):
            L,pos=Lam(d,z1,Dp,g); print(f'\n{name} gamma={g} z1={z1:.6f} Lambda={L:.6f} all coefficients positive:{pos}')
            for ak in np.arange(2.25,6.3,0.25):       # α k0/π
                al=np.arccosh(1/np.sqrt(1+9*g)); e=z1/(ak*np.pi/al)
                if np.pi*ak*np.pi/al>27 or e>0.75: continue
                la,k0,_=lam(P,z1,e,g); m=e*e*np.exp(np.pi*k0)*la
                print(f'eps={e:.4f} k0={k0:.4f} ak0/pi={al*k0/np.pi:.3f} scaled={m:+.4f} 2L sin={2*L*np.sin(al*k0):+.4f}')
