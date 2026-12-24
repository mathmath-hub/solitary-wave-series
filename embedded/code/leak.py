"""Solves the time-dependent equation from u_* (g=0.18) and compares |psi-e^{it}u_*|^2 with Gamma t,
Gamma=8 pi^2 eps lambda^2/|dP/dz|. Argument: k0=1/eps. Not part of a proof."""
import numpy as np
from cubic_quintic import lam
def run(K,g=0.18,T=4.):
    e=1/K
    la,k0,al,u,k=lam(e,g,full=True); h=k[1]-k[0]
    # back to physical space
    n=8192; L=300.; x=(np.arange(n)-n//2)*L/n; m=abs(x)<40
    U=np.zeros(n); U[m]=(np.cos(np.outer(x[m],k))@u)*h
    q=2*np.pi*np.fft.fftfreq(n,L/n); Om=(1+q*q)*(1-(e*q)**2)
    mask=abs(q)<30; dt=2e-4; Pz=abs((e*e+1)*(-2)); G=8*np.pi**2*e*la**2/Pz
    dt=min(dt,.5/abs(Om[mask]).max()*5)
    E1=np.exp(-1j*(Om-1)*dt)*mask; psi=U.astype(complex); out=[]; N=int(round(T/dt)); t=0
    nl=lambda p,d: p*np.exp(1j*d*(abs(p)**2-g*abs(p)**4))
    pts=[int(N*f) for f in (.125,.25,.5,.75,1)]
    psi=nl(psi,dt/2)
    for i in range(1,N+1):
        psi=np.fft.ifft(E1*np.fft.fft(psi))
        if i in pts:
            p=nl(psi,dt/2); t=i*dt; r=p*np.exp(-1j*t)-U; out.append((t,(abs(r)**2).sum()*L/n/(G*t),(abs(p)**2)[abs(x)>12].sum()*L/n/(G*t)))
        psi=nl(psi,dt)
    print(f'eps={e:.4f} lambda={la:+.4e} Gamma={G:.3e} dt={dt:.1e}')
    for o in out: print('  t=%.2f  |r|^2/(Gamma t)=%.3f  mass in |x|>12/(Gamma t)=%.3f'%o)
if __name__=='__main__':
    import sys; run(float(sys.argv[1]))
