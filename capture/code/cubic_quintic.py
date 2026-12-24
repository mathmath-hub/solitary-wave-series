"""Case (C), (1+k^2)(1-eps^2 k^2) u^ = [u^3-g u^5]^: lambda from the modified equation, compared with
eps^{3/2} e^{pi k0/2} lambda ~ 2 Lambda cos(alpha k0-pi/4), and the zeros of lambda. Not part of a proof."""
import numpy as np
from scipy.optimize import brentq
from mpmath import mp,mpf,gamma
def Lam(g,J=100):
    """D=z²-z⁴. W=z^{-1/2}Σ w_j z^{2j}, D W=g W^{*5}. With b_j=w_j Gamma(2j+1/2) convolutions become products of power series."""
    mp.dps=60; g=mpf(g)
    b=[(3/(4*g))**mpf('0.25')]            # b_0=C0
    def mul(x,y,n): return [sum(x[i]*y[m-i] for i in range(m+1)) for m in range(n)]
    p5=None
    for j in range(1,J):
        c=b+[mpf(0)]; c2=mul(c,c,j+1); c4=mul(c2,c2,j+1); T=sum(c[i]*c4[j-i] for i in range(j+1))
        G=gamma(2*j+mpf(5)/2)
        wprev=b[j-1]/gamma(2*(j-1)+mpf(1)/2)
        # 1/Γ(2j+1/2) b_j - w_{j-1} = g(T+5 b0^4 b_j)/Γ(2j+5/2)
        b.append((wprev+g*T/G)/(1/gamma(2*j+mpf(1)/2)-g*5*b[0]**4/G))
    w=[b[j]/gamma(2*j+mpf(1)/2) for j in range(J)]
    # near the pole W ~ Lambda/(2(1-z)) ~ Lambda/(1-z^2), so w_j -> Lambda
    n=J//4; t=[w[n],w[2*n],w[4*n-1]]; ra=[2*t[1]-t[0],2*t[2]-t[1]]
    return float((4*ra[1]-ra[0])/3),float(w[-1]),min(w)>0
def lam(e,g,h=0.05,kmax=24.,full=False):
    k0=1/e; n=int(kmax/h)
    while min(abs(np.arange(n+1)*h-k0))<h/20: h*=1.007
    k=np.arange(-n,n+1)*h; b=np.sqrt(1-16*g/3); al=.5*np.arccosh(1/b)
    # transform of u0 by the trapezoidal rule on a shifted line, which keeps the relative accuracy of small values
    s=1.45; dx=.005; xi=np.arange(-45,45,dx)
    z=xi+1j*s; q=1+b*np.cosh(2*z)
    r=np.exp(-.5*(np.log(np.abs(q))+1j*np.unwrap(np.angle(q)))); i0=len(xi)//2
    r*=np.exp(1j*np.round(np.angle(2*r[i0]/ (2*np.exp(-.5*np.log(q[i0]+0j))))/np.pi)*np.pi)
    kp=k[n:]; U0=np.array([(2*r*np.exp(1j*kk*xi)).sum()*dx for kk in kp])*np.exp(-kp*s)/(2*np.pi)
    u=np.concatenate([U0.real[:0:-1],U0.real])
    chi=(np.exp(-(k-k0)**2)+np.exp(-(k+k0)**2))/(1+np.exp(-4*k0**2)); Pk=(1+k*k)*(1-(e*k)**2)
    I=np.arange(2*n+1)[:,None]-np.arange(2*n+1)[None,:]+n; ok=(I>=0)&(I<=2*n); I=np.where(ok,I,0)
    M=lambda v:np.where(ok,v[I],0)*h
    ip=np.sinc((k0-k)/h); it=0
    for it in range(12):
        A1=M(u); u2=A1@u; A2=M(u2); u4=A2@u2; N=A2@u-g*(M(u4)@u); J=3*A2-5*g*M(u4)
        R=Pk*u-N+(ip@N)*chi; A=np.diag(Pk)-J+np.outer(chi,ip@J)
        A=A[n:,n:]+np.hstack([np.zeros((n+1,1)),A[n:,:n][:,::-1]])
        du=np.linalg.solve(A,-R[n:]); u=u+np.concatenate([du[:0:-1],du])
        if max(abs(du))<1e-13: break
    A1=M(u); u2=A1@u; u3=M(u2)@u; N=u3-g*(M(u2)@u3); err=max(abs(du)); return (ip@N,k0,al,u,k) if full else (ip@N,k0,al,err)
if __name__=='__main__':
    for g in (0.18,0.15):
        L,last,pos=Lam(g); print(f'\ng={g} Lambda={L:.5f} (last coefficient {last:.4f}) all coefficients positive:{pos}')
        al=.5*np.arccosh(1/np.sqrt(1-16*g/3)); F=lambda e:(lambda t:t[0]*np.exp(np.pi*t[1]/2)*e**1.5)(lam(e,g))
        ks=np.arange(3.5,14.6,.75 if g==.18 else 1.); v=[]
        for K in ks:
            a,k0,_,err=lam(1/K,g); m=a*np.exp(np.pi*K/2)*K**-1.5; v.append(m)
            print(f'k0={K:.2f} eps={1/K:.4f} scaled={m:+.4f} predicted={2*L*np.cos(al*K-np.pi/4):+.4f} newton={err:.0e}')
        for i in range(len(ks)-1):
            if v[i]*v[i+1]<0:
                e=brentq(F,1/ks[i+1],1/ks[i],xtol=1e-6); x=(al/e-.75*np.pi)/np.pi
                print(f'zero eps={e:.6f}  (αk0-3π/4)/π={x:.4f}')
