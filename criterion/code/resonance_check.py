"""Model with one resonance: P=(e^2+z^2)(1+e^2-z^2), F=(1+5 s e^2) y^2-(10/3) s y^3.
s=0 is a fifth-order KdV equation; s=1 has an exact solution.
(1) U_+ computed directly on the line k=e^{it}x, (2) lateral Borel sum of the series,
(3) defect lam of the modified equation on the real axis.
Usage: python resonance_check.py 0 0.25 series   (s, e, and optionally the series)
Prediction: U_+ - U_- = -4 pi i e lam/P_z(z0) (1+O(e))."""
import numpy as np, mpmath as mp
mp.mp.dps=60
def series(s,N):
    s=mp.mpf(s)
    def d2(p):
        q=[mp.mpf(0)]*(len(p)+1)
        for k,a in enumerate(p): q[k]+=k*k*a; q[k+1]-=k*(k+mp.mpf(1)/2)*a
        return q
    def mul(p,q):
        r=[mp.mpf(0)]*(len(p)+len(q)-1)
        for i,a in enumerate(p):
            if a:
                for j,b in enumerate(q): r[i+j]+=a*b
        return r
    U=[[mp.mpf(0),mp.mpf(3)/2]]; Q=[mul(U[0],U[0])]
    for n in range(1,N+1):
        r=[mp.mpf(0)]*(n+6)
        def add(p,c):
            for i,a in enumerate(p):
                if i<len(r): r[i]+=c*a
        # (1+e^2)u-u''-e^2u'''' = (1+5s e^2)u^2-(10/3)s e^2 u^3
        for i in range(1,n): add(mul(U[i],U[n-i]),1)
        add(U[n-1],-1); add(d2(d2(U[n-1])),1)
        if s:
            add(Q[n-1],5*s)
            for i in range(n): add(mul(Q[i],U[n-1-i]),-mp.mpf(10)/3*s)
        u=[mp.mpf(0)]*(n+2)
        for k in range(n+1,0,-1):
            up=(1-(k+1)**2)*u[k+1] if k+1<=n+1 else 0
            u[k]=(r[k+1]-up)/(k*(k+mp.mpf(1)/2)-3)
        U.append(u); q=[mp.mpf(0)]*(n+3)
        for i in range(n+1):
            for a,x in enumerate(mul(U[i],U[n-i])): q[a]+=x
        Q.append(q)
    return [sum(u) for u in U]
def lateral(c,e,t=0.35):
    N=len(c)-1; a=[c[n]/mp.factorial(2*n) for n in range(N+1)]; m=N//2
    try: p,q=mp.pade(a[:2*m+1],m,m)
    except ZeroDivisionError: return c[0]+0j
    w=mp.expj(t); f=lambda x:(lambda s: mp.polyval(p[::-1],s*s)/mp.polyval(q[::-1],s*s)*mp.exp(-s/e)/e*w)(x*w)
    return mp.quad(f,mp.linspace(0,60*e,31))
n=1200; X=12.0
def rotated(s,e,t):
    """L: k=e^{it}x. The transform is even; convolutions by the trapezoidal rule."""
    h=X*0+0.05; x=np.arange(-n,n+1)*h; w=np.exp(1j*t); k=w*x; z2=(e*k)**2
    M=e*e/((e*e+z2)*(1+e*e-z2)); v=1.5*2*x*w/np.sinh(np.pi*x*w+1e-300); v[n]=1.5*2/np.pi
    L=8192; F=np.fft.fft
    def conv(a,b): return np.fft.ifft(F(a,L)*F(b,L))[n:3*n+1]*h*w
    return solve(M,v,conv,s,e,k,x,h*w)
def solve(M,v,conv,s,e,k,x,dk,fix=None):
    def G(v):
        q=conv(v,v); N=(1+5*s*e*e)*q-(10/3)*s*e*e*conv(q,v)
        return fix(N,v) if fix else M*N
    # Newton-GMRES
    from scipy.sparse.linalg import gmres, LinearOperator
    for it in range(12):
        r=G(v)-v
        if np.max(abs(r))<1e-15: break
        d=1e-7
        A=LinearOperator((len(v),)*2,dtype=complex,matvec=lambda a:(lambda a:a-(G(v+d*a)-G(v-d*a))/(2*d))((a.ravel()+a.ravel()[::-1])/2)+(a.ravel()-a.ravel()[::-1])/2)
        dv,_=gmres(A,r,rtol=1e-10,atol=0,restart=60,maxiter=5); dv=(dv+dv[::-1])/2; v=v+dv
        if np.max(abs(dv))<3e-15: break
    return np.sum(v)*dk, v
def defect(s,e):
    """Real axis. v=e^2(N-N(k0)chi)/P, chi = pair of Gaussians, lam=N(k0)."""
    k0=np.sqrt(1+e*e)/e; m=round(k0/0.05-0.5); h=k0/(m+0.5); x=np.arange(-n,n+1)*h; z2=(e*x)**2
    P=(e*e+z2)*(1+e*e-z2); chi=(np.exp(-(x-k0)**2)+np.exp(-(x+k0)**2))/(1+np.exp(-4*k0*k0))
    v=1.5*2*x/np.sinh(np.pi*x+1e-300); v[n]=3/np.pi; L=8192
    def conv(a,b): return np.fft.ifft(np.fft.fft(a,L)*np.fft.fft(b,L))[n:3*n+1]*h
    last=[0]
    def at(N): # value at a half grid point by band-limited interpolation
        d=k0/h-np.arange(-n,n+1); return np.sum(N*np.sinc(d)*np.exp(-(d/60)**2))
    def fix(N,v): last[0]=at(N); return e*e*(N-last[0]*chi)/P
    U,v=solve(None,v.astype(complex),conv,s,e,x,x,h,fix); return U.real,last[0].real
if __name__=='__main__':
    import sys
    s,e,ser=float(sys.argv[1]),float(sys.argv[2]),len(sys.argv)>3   # e.g. python resonance_check.py 0 0.25 series
    U1,_=rotated(s,e,0.3); Us,lam=defect(s,e); z0=np.sqrt(1+e*e); Pz=(e*e+z0*z0)*(-2*z0); pred=-2*np.pi*e*lam/Pz
    B='' if not ser else f' lateral Borel={complex(lateral(series(s,50),mp.mpf(e))):.10f}'
    print(f's={s} e={e} line={U1:.10f}{B} ImU+={U1.imag:.4e} predicted={pred:.4e} ratio={U1.imag/pred:.4f}')
