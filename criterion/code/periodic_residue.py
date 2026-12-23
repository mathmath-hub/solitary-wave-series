"""Periodic waves C u_n + D(en)/e^2 u_n = (u^2)_n (C=4, period 2pi) for complex e.
Computes the residue (1/2pi i) oint u_n de around the resonance e ~ z/n. A nonzero value
means that the solution is not analytic there. (For the first case with n=3 the path moves to another
solution, so that line is not meaningful.)"""
import numpy as np
N=48; C=4.0
n=np.arange(N+1)
def solve(e,b,g,u):
    S=C+n**2+b*e**2*n**4*1.0+g*e**4*n**6*1.0
    for it in range(60):
        full=np.concatenate([u[:0:-1],u]); sq=np.convolve(full,full)[2*N:3*N+1]
        T=np.zeros((N+1,N+1),complex)
        for j in range(N+1):
            for m in ({j,-j}):
                idx=np.arange(N+1)-m; ok=abs(idx)<=N; T[ok,j]+=full[idx[ok]+N]
        r=S*u-sq; du=np.linalg.solve(np.diag(S)-2*T,-r); u=u+du
        if np.max(abs(du))<1e-14*np.max(abs(u)): return u
    raise RuntimeError('no convergence')
def start():
    from scipy.optimize import brentq
    x=np.linspace(0,2*np.pi,4096,endpoint=False)
    # start from the KdV wave: a row of sech^2
    u=sum(1.5*C/np.cosh(np.sqrt(C)*(x-2*np.pi*j)/2)**2 for j in range(-6,8))
    f=np.fft.fft(u)/4096; return solve(1e-6,0,0,f[:N+1])
u0=start(); print('crest',(u0[0]+2*u0[1:].sum()).real)
for nm,b,g,z in [('oblique zeros D=z^2-z^4+z^6',-1,1,np.exp(1j*np.pi/6)),('imaginary zeros D=z^2+z^4, same e',1,0,np.exp(1j*np.pi/6))]:
    for m in (3,4,5,6,8):
        S=lambda e:C+m**2+b*e**2*m**4+g*e**4*m**6
        e0=z/m
        if g:  # zero of the denominator
            r=np.roots([g*m**6,b*m**4,C+m**2]); r=np.sqrt(r+0j); e0=r[np.argmin(abs(r-z/m))]
        R=0.12*abs(e0); path=np.linspace(0,1,40)*(e0+R); u=u0
        for e in path[1:]: u=solve(e,b,g,u)
        us=u; M=256; I=0
        for j in range(M):
            e=e0+R*np.exp(2j*np.pi*j/M); u=solve(e,b,g,u); I+=u[m]*R*np.exp(2j*np.pi*j/M)/M
        u=solve(e0+R,b,g,u)
        print(f'{nm} n={m} e0={e0:.4f} Re(1/e0)={(1/e0).real:.2f} |residue|={abs(I):.2e} change after one turn={np.max(abs(u-us)):.1e} |u_n|={abs(us[m]):.1e}')
