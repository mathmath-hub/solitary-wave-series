import numpy as np, sys
from scipy.optimize import newton_krylov
g=float(sys.argv[1]); m=4
b=np.sqrt(1-g*(m+1)**2/m)
T=400.0; n=8192
xi=(np.arange(n)-n//2)*(T/n); h=T/n
k=2*np.pi*np.fft.fftfreq(n,d=h)
u0=((m+1)/(1+b*np.cosh((m-1)*xi)))**(1/(m-1))
hat=lambda u: np.real(np.fft.fft(np.fft.ifftshift(u)))*h/(2*np.pi)
inv=lambda U: np.fft.fftshift(np.real(np.fft.ifft(U)))*2*np.pi/h
hat_at=lambda u,kk: np.sum(u*np.cos(kk*xi))*h/(2*np.pi)
Nf=lambda u: u**m-g*u**(2*m-1)
# residual of u0 for u''=u-f(u)
r=inv(hat(u0)*(1+k**2)-hat(Nf(u0))); print('g',g,'b',b,'resid u0',np.max(abs(r)))
if b<1: beta=np.pi/(m-1); al=np.arccosh(1/b)/(m-1)
else: beta=(np.pi-np.arccos(1/b))/(m-1); al=0
a=1/(m-1)
print('beta',beta,'alpha',al, 'period in k0', np.pi/al if al>0 else None)
u=u0.copy()
for k0 in np.arange(4,30.01,0.5):
    eps=1/k0
    chi=(np.exp(-(k-k0)**2)+np.exp(-(k+k0)**2))/(1+np.exp(-4*k0**2))
    Pe=(1+k**2)*(1-eps**2*k**2)
    F=lambda v: inv((hat(Nf(v))-hat_at(Nf(v),k0)*chi)/Pe)-v
    u=newton_krylov(F,u.copy(),f_tol=1e-14,maxiter=300)
    l=hat_at(Nf(u),k0)
    print('%5.1f %+.4e scaled %+.4f'%(k0,l,l*eps**(1+a)*np.exp(beta*k0)),flush=True)
