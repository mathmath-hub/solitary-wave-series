"""Second, independent program for case (C), g=0.18: size of lambda relative to the leading term. Not part of a proof."""
import numpy as np
from scipy.optimize import newton_krylov
g=0.18; b=np.sqrt(1-16*g/3); al=np.arccosh(1/b)/2; Lam=2.45259
T=400.0; n=8192
xi=(np.arange(n)-n//2)*(T/n); h=T/n
k=2*np.pi*np.fft.fftfreq(n,d=h)
u0=2/np.sqrt(1+b*np.cosh(2*xi))
hat=lambda u: np.real(np.fft.fft(np.fft.ifftshift(u)))*h/(2*np.pi)
inv=lambda U: np.fft.fftshift(np.real(np.fft.ifft(U)))*2*np.pi/h
hat_at=lambda u,kk: np.sum(u*np.cos(kk*xi))*h/(2*np.pi)
def lam(eps):
    k0=1/eps
    chi=(np.exp(-(k-k0)**2)+np.exp(-(k+k0)**2))/(1+np.exp(-4*k0**2))
    Pe=(1+k**2)*(1-eps**2*k**2)
    def F(u):
        N=u**3-g*u**5
        return inv((hat(N)-hat_at(N,k0)*chi)/Pe)-u
    u=newton_krylov(F,u0.copy(),f_tol=1e-14,maxiter=300)
    N=u**3-g*u**5
    return hat_at(N,k0)
print('n  eps  ratio=scaled/(2Lambda cos)')
for m in range(1,9):
    k0=(m*np.pi+np.pi/4)/al; eps=1/k0
    l=lam(eps); sc=l*eps**1.5*np.exp(np.pi*k0/2)
    print(m, round(eps,5), sc/(2*Lam*np.cos(al*k0-np.pi/4)))
