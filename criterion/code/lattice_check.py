"""Lattice with quadratic nearest-neighbour forces (FPUT type): c^2 r = sinc^2(z/2)(r+r^2).
D=c^2-sinc^2 has no real zero except 0. r=e^2 u."""
import numpy as np, mpmath as mp
from model_check import borel
mp.mp.dps=60
def d2(p):
    q=[mp.mpf(0)]*(len(p)+1)
    for k,a in enumerate(p): q[k]+=k*k*a; q[k+1]-=k*(k+mp.mpf(1)/2)*a
    return q
def series(N):
    a=[2/mp.factorial(2*j+2) for j in range(N+3)]
    pw=lambda p,m:(lambda L:[L.append(d2(L[-1])) for _ in range(m)] and L or L)([p])
    U=[[mp.mpf(0),mp.mpf(1)/8]]; PU=[pw(U[0],N+2)]; PQ=[]
    def sq(n):
        r=[mp.mpf(0)]*(n+3)
        for i in range(n+1):
            for x,A in enumerate(U[i]):
                for y,B in enumerate(U[n-i]): r[x+y]+=A*B
        return r
    PQ.append(pw(sq(0),N+2))
    for n in range(1,N+1):
        r=[mp.mpf(0)]*(n+4)
        def add(p,c):
            for i,v in enumerate(p):
                if i<len(r): r[i]+=c*v
        for i in range(1,n):
            for x,A in enumerate(U[i]):
                for y,B in enumerate(U[n-i]): r[x+y]+=A*B
        for j in range(1,n+1): add(PQ[n-j][j],a[j])
        for j in range(2,n+2): add(U[n+1-j],-a[j]); add(PU[n+1-j][j],a[j])
        r=[12*v for v in r]   # (1-d^2)u_n - 24 u0 u_n = r, 24u0=3w
        u=[mp.mpf(0)]*(n+2)
        for k in range(n+1,0,-1):
            up=(1-(k+1)**2)*u[k+1] if k+1<=n+1 else 0
            u[k]=(r[k+1]-up)/(k*(k+mp.mpf(1)/2)-3)
        U.append(u); PU.append(pw(u,N+2-n)); PQ.append(pw(sq(n),N+2-n))
    return [sum(u) for u in U]
def direct(e,L=40*np.pi/3,N=512):
    x=np.arange(N)*2*L/N-L; k=np.fft.fftfreq(N,1/N)*np.pi/L
    m=np.sinc(e*k/2/np.pi)**2; c2=(np.sinh(e/2)/(e/2))**2
    K=np.real(np.fft.ifft(np.fft.fft(np.eye(N),axis=0)*(e*e*m/(c2-m))[:,None],axis=0))
    u=np.cosh(x/2)**-2/8; J=np.roll(np.eye(N)[::-1],1,axis=0)
    for it in range(40):
        r=u-K@(u*u); A=np.eye(N)-2*K*u[None,:]
        du=np.linalg.lstsq(np.vstack([A,np.eye(N)-J]),np.concatenate([-r,0*u]),rcond=None)[0]; u=u+du
        if np.max(abs(du))<1e-14: break
    return u[N//2]
if __name__=='__main__':
    c=series(40); print([mp.nstr(v,6) for v in c[:5]])
    w=mp.findroot(lambda w: mp.sin(w)+w, mp.mpc(4.2,2.25)); print('first zero z=',mp.nstr(2*w,8))
    lam=mp.mpf(9); cs=[v*lam**(2*n) for n,v in enumerate(c)]   # rescale the variable by 9 to balance the coefficients
    for e in (1.0,1.5,2.0,3.0):
        B,rt=borel(cs,mp.mpf(e)/lam); d=direct(e); t=[abs(c[n]*mp.mpf(e)**(2*n)) for n in range(41)]
        n0=t.index(min(t)); tr=sum(c[n]*mp.mpf(e)**(2*n) for n in range(n0))
        print(f'e={e} direct={d:.12f} |Borel-direct|={float(abs(B-d)):.1e} |truncation({n0} terms)-direct|={float(abs(tr-d)):.1e}')
    print('Pade poles /pi',[mp.nstr(r*lam/mp.pi,5) for r in sorted(rt,key=abs)[:5]])
