"""Euler equations for water of depth 1 with Bond number B, in conformal variables.
 y = surface elevation, a=(z coth z)y, S=(1+a)^2+y'^2,
 1/2(1/S-1)+beta*y-B*beta*(y''(1+a)-y'a')/S^{3/2}=0, beta=e cot e/(1-B e^2).
Compares the Borel sum of the formal series (rational coefficients, polynomials in
w=sech^2(x/2)) with the wave computed directly. Usage: python capillary_check.py 22"""
import sys, numpy as np, mpmath as mp
from flint import fmpq, fmpq_poly
from model_check import borel
mp.mp.dps=60
def series(B,N):
    M=N+2; K=2*M+8          # the power m of E=e^2 is stored as w^(K m)
    cut=lambda p: p.truncate(K*(M+1)) if hasattr(p,'truncate') else fmpq_poly(p.coeffs()[:K*(M+1)])
    mul=lambda p,q: cut(p*q)
    W=lambda c,m,k: fmpq_poly([0]*(K*m+k)+[c])
    w2=fmpq_poly([0,0,1,-1])
    def split(p):
        c=p.coeffs(); return [c[K*m:K*(m+1)] for m in range((len(c)+K-1)//K)]
    def join(L):
        r=[]
        for l in L: r+=list(l)+[fmpq(0)]*(K-len(l))
        return cut(fmpq_poly(r))
    def dw(p): return join([[c*k for k,c in enumerate(l)][1:] for l in split(p)])
    def d2(p):
        o=[]
        for l in split(p):
            q=[fmpq(0)]*(len(l)+1)
            for k,c in enumerate(l): q[k]+=k*k*c; q[k+1]-=fmpq(k*(2*k+1),2)*c
            while len(q)>K: assert q[-1]==0; q.pop()
            o.append(q)
        return join(o)
    E=W(fmpq(1),1,0)
    ber=[fmpq.bernoulli(2*j) if hasattr(fmpq,'bernoulli') else None for j in range(M+2)]
    if ber[0] is None:
        import sympy; ber=[fmpq(int(sympy.bernoulli(2*j).p),int(sympy.bernoulli(2*j).q)) for j in range(M+2)]
    fac=lambda n: fmpq(1) if n<2 else fac(n-1)*n
    cc=[ber[j]*fmpq(4)**j/fac(2*j) for j in range(M+2)]   # z coth z = sum cc z^{2j}
    # beta: e cot e = sum cc (-1)^j E^j,  /(1-B E)
    be=[]; 
    for m in range(M+1): be.append(cc[m]*(-1)**m+(B*be[-1] if m else 0))
    beta=sum((W(be[m],m,0) for m in range(M+1)),fmpq_poly([0]))
    third=fmpq(1,3)-B
    def resid(y):
        a=fmpq_poly([0]); t=y; Ej=fmpq_poly([1])
        for j in range(M+1):
            a+=mul(Ej,t)*(cc[j]*(-1)**j); t=d2(t); Ej=mul(Ej,E)
        yy=mul(mul(mul(dw(y),dw(y)),w2),E); ya=mul(mul(mul(dw(y),dw(a)),w2),E); y2=mul(d2(y),E)
        S=mul(a,a)+2*a+yy                     # S-1
        def pw(al):
            r=fmpq_poly([1]); t=fmpq_poly([1]); c=fmpq(1)
            for j in range(1,M+1):
                t=mul(t,S); c=c*(al-(j-1))/j; r+=t*c
            return r
        return (pw(fmpq(-1))-1)*fmpq(1,2)+mul(beta,y)-mul(mul(beta,y2+mul(y2,a)-ya),pw(fmpq(-3,2)))*B
    y=W(third,1,1); out=[third]
    for n in range(1,N+1):
        r=split(resid(y)); 
        assert all(c==0 for l in r[:n+2] for c in l), n
        r=list(r[n+2])+[fmpq(0)]*K if len(r)>n+2 else [fmpq(0)]*K
        # the linear part of resid is -(1/3-B)(1-d^2)u+3u0u, hence (1-d^2-3w)u = r/(1/3-B)
        u=[fmpq(0)]*(n+3)
        for k in range(n+1,0,-1):
            u[k]=(r[k+1]/third-(1-(k+1)**2)*u[k+1])/(fmpq(k*(2*k+1),2)-3)
        out.append(sum(u,fmpq(0)))
        y+=fmpq_poly([0]*(K*(n+1))+u)
    return [mp.mpf(int(c.p))/int(c.q) for c in out]
def direct(B,e,N=256,L=12*np.pi):
    n=N//2; k=np.arange(n+1)*np.pi/L; z=e*k; C=np.where(z>0,z/np.tanh(np.where(z>0,z,1)),1.0)
    be=e/np.tan(e)/(1-B*e*e); x=np.arange(N)*L/n
    full=lambda f:np.concatenate([f,f[-2:0:-1]])
    def op(f,s,odd=False):
        g=np.fft.irfft(np.fft.rfft(full(f))*s,N); return g[:n+1]
    def R(f):
        y=e*e*f; a=op(y,C); a1=op(y,1j*z*C); y1=op(y,1j*z); y2=op(y,-z*z); S=(1+a)**2+y1**2
        return (0.5*(1/S-1)+be*y-B*be*(y2*(1+a)-y1*a1)*S**-1.5)/e**4
    f=(1/3-B)/np.cosh(np.minimum(x[:n+1],L)/2)**2
    for it in range(12):
        r=R(f); J=np.zeros((n+1,n+1)); h=1e-5
        for j in range(n+1):
            d=np.zeros(n+1); d[j]=h; J[:,j]=(R(f+d)-R(f-d))/(2*h)
        df=np.linalg.solve(J,-r); f=f+df
        if np.max(abs(df))<1e-12: break
    return f[0],abs(f[-1])
if __name__=='__main__':
    N=int(sys.argv[1]) if len(sys.argv)>1 else 20
    for B in (fmpq(0),fmpq(1,2),fmpq(1)):
        c=series(B,N); print('B=',B,' coefficients',[mp.nstr(v,8) for v in c[:4]])
        for e in (0.2,0.3,0.4):
            if float(B)*e*e>=0.3: continue
            d,t=direct(float(B.p)/float(B.q),e); V=borel(c,mp.mpf(e))[0]
            s=[abs(c[n]*mp.mpf(e)**(2*n)) for n in range(N+1)]; n0=s.index(min(s)); tr=sum(c[n]*mp.mpf(e)**(2*n) for n in range(n0))
            print(f'  e={e} crest/e^2 direct={d:.11f} |Borel-direct|={float(abs(V-d)):.1e} |truncation({n0} terms)-direct|={float(abs(tr-d)):.1e} tail={t:.0e}')
