"""Model C(e)u - u'' + b e^2 u'''' - g e^4 u^(6) = u^2, D(z)=z^2+b z^4+g z^6.
Compares the Borel sum of the series with the solitary wave computed directly.
C=-D(ie)/e^2 makes the tail decay like e^{-|x|}."""
import sys, numpy as np, mpmath as mp
mp.mp.dps=60
def series(b,g,N):
    # u_n is a polynomial in w=sech^2(x/2). (w^k)''=k^2 w^k - k(k+1/2) w^{k+1}
    b,g=mp.mpf(b),mp.mpf(g)
    def d2(p):
        q=[mp.mpf(0)]*(len(p)+1)
        for k,a in enumerate(p):
            q[k]+=k*k*a; q[k+1]-=k*(k+mp.mpf(1)/2)*a
        return q
    U=[[mp.mpf(0),mp.mpf(3)/2]]
    def add(r,p,c):
        for i,a in enumerate(p): r[i]+=c*a
    D4=[d2(d2(U[0]))]; D6=[d2(D4[0])]
    for n in range(1,N+1):
        r=[mp.mpf(0)]*(n+6)
        for i in range(1,n):
            for a,x in enumerate(U[i]):
                for c,y in enumerate(U[n-i]): r[a+c]+=x*y
        add(r,U[n-1],b); add(r,D4[n-1],-b)
        if n>=2: add(r,U[n-2],-g); add(r,D6[n-2],g)
        u=[mp.mpf(0)]*(n+2)
        for k in range(n+1,0,-1):   # match the coefficient of w^{k+1}
            up=(1-(k+1)**2)*u[k+1] if k+1<=n+1 else 0
            u[k]=(r[k+1]-up)/(k*(k+mp.mpf(1)/2)-3)
        U.append(u); D4.append(d2(d2(u))); D6.append(d2(D4[-1]))
    return [sum(u) for u in U]
def borel(c,e):
    N=len(c)-1; a=[c[n]/mp.factorial(2*n) for n in range(N+1)]
    m=N//2; p,q=mp.pade(a[:2*m+1],m,m)
    f=lambda s: mp.polyval(p[::-1],s*s)/mp.polyval(q[::-1],s*s)*mp.exp(-s/e)/e
    roots=[mp.sqrt(r) for r in mp.polyroots(q[::-1],maxsteps=500,extraprec=400)]
    return mp.quad(f,mp.linspace(0,60*e,25)),roots
def direct(b,g,e,L=40*np.pi/3,N=512):
    x=np.arange(N)*2*L/N-L; k=np.fft.fftfreq(N,1/N)*np.pi/L
    z=e*k; C=1-b*e*e+g*e**4
    S=C+k**2+b*e**2*k**4+g*e**4*k**6
    if np.min(S)<=0: note='denominator changes sign'
    else: note=''
    # Newton's method after applying the inverse of the linear part
    F=np.fft.fft(np.eye(N),axis=0); K=np.real(np.fft.ifft(F/S[:,None],axis=0))
    u=1.5/np.cosh(x/2)**2
    J=np.eye(N)[::-1]; J=np.roll(J,1,axis=0)      # even symmetry
    P=(np.eye(N)+J)/2
    for it in range(30):
        r=u-K@(u*u); A=np.eye(N)-2*K*u[None,:]
        du=np.linalg.lstsq(np.vstack([A,np.eye(N)-J]),np.concatenate([-r,0*u]),rcond=None)[0]
        u=u+du
        if np.max(abs(du))<1e-13: break
    return u[N//2],np.max(abs(u[:8])),note
if __name__=='__main__':
    for name,b,g in [('zeros imaginary: D=z^2+z^4',1,0),('zeros oblique: D=z^2-z^4+z^6',-1,1),('zeros real: D=z^2-z^4',-1,0)]:
        c=series(b,g,60); print('##',name)
        print(' signs of coefficients 20-49:',''.join('+' if v>0 else '-' for v in c[20:50]))
        for e in (0.15,0.2,0.25,0.3):
            B,rt=borel(c,mp.mpf(e)); d,tail,note=direct(b,g,e)
            t=[abs(c[n]*mp.mpf(e)**(2*n)) for n in range(61)]; n0=t.index(min(t)); tr=sum(c[n]*mp.mpf(e)**(2*n) for n in range(n0))
            print(f' e={e} direct={d:.13f} |Borel-direct|={float(abs(B-d)):.1e} |best truncation-direct|={float(abs(tr-d)):.1e} tail={tail:.1e} {note}')
        near=sorted(rt,key=abs)[:5]; print(' Pade poles (s) /pi:',[mp.nstr(r/mp.pi,5) for r in near])
