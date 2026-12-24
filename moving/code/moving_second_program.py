# independent check of moving embedded soliton: physical-space FFT + newton_krylov
import numpy as np
from scipy.optimize import newton_krylov, fsolve
g=0.18; b=np.sqrt(1-16*g/3)
L=240.; n=8192; x=(np.arange(n)-n//2)*L/n; dx=L/n
k=2*np.pi*np.fft.fftfreq(n,d=dx)
u0=2/np.sqrt(1+b*np.cosh(2*x))+0j
fwd=lambda u: np.fft.fft(np.fft.ifftshift(u))
bwd=lambda U: np.fft.fftshift(np.fft.ifft(U))
N=lambda u: np.abs(u)**2*u-g*np.abs(u)**4*u
hatK=lambda v,K: np.sum(v*np.exp(-1j*K*x))*dx
state={'u':u0.copy()}
def lam(p,ret=False):
    Kp,Km=p; K=[Kp,-Km]
    P=(1+k**2)*(1-k/Kp)*(1+k/Km)
    chi=[np.exp(-(k-q)**2) for q in K]
    def F(v):
        u=v[:n]+1j*v[n:]; Nu=N(u); U=fwd(Nu)
        for c,q in zip(chi,K): U=U-hatK(Nu,q)/dx*c
        r=bwd(U/P)-u
        return np.concatenate([r.real,r.imag])
    v0=np.concatenate([state['u'].real,state['u'].imag])
    v=newton_krylov(F,v0,f_tol=1e-13,maxiter=200)
    u=v[:n]+1j*v[n:]; state['u']=u
    Nu=N(u); l=np.array([hatK(Nu,q) for q in K])
    if ret: return l,u
    s=np.array([np.exp(np.pi*abs(q)/2)*abs(q)**-1.5 for q in K])
    lr=l*s
    return np.array([lr[0].real,lr[1].real]), np.max(abs(l.imag)/abs(l).max())
for p in [(4.96957728,4.96957728),(8.19838562,5.14657052)]:
    v,im=lam(p); print(p,'scaled lam',v,'rel imag',im)
sol=fsolve(lambda p: lam(p)[0],[8.3,5.0],xtol=1e-10)
print('my solution',sol,'resid',lam(sol)[0])
l,u=lam(sol,True)
# symmetry check u(-x)=conj u(x)
print('sym err',np.max(abs(u[1:][::-1]-np.conj(u[1:]))))
for d in [(.2,0),(-.2,0),(0,.2),(0,-.2)]:
    print('perturb',d,lam(sol+np.array(d))[0])
