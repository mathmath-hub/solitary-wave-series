"""Exploration in floating point. (1+ε⁴k0-2β s)((1+c)²+d²)=1, β=1+ε²b, 1/(bottom speed)=1+ε²Σ2h_n cos nξ, h_1=(2/3)/sinh T fixed.
Unknowns (k0,b,h_2..h_N). Newton's method for complex ε, following the circle Re(1/ε)=1/D from 0."""
import numpy as np, sys
def setup(e,N):
    n=np.arange(N+1); z=e*n; c=np.cosh(z); d=np.sinh(z); s=np.where(n>0,np.sinh(z)/np.where(n>0,z,1),1); return n,c,d,s
def mul(a,b,N,sg=1):  # a,b: coefficients 0..N (even); odd times odd for sinh
    A=np.concatenate([a[:0:-1],a]); B=np.concatenate([b[:0:-1],b]); return np.convolve(A,B)[2*N:3*N+1]
def mulodd(a,b,N):    # a,b: i*(odd) coefficients. d(ξ)=Σ i sinh z h e^{inξ} => d²=-(odd*odd)
    A=np.concatenate([-a[:0:-1],a]); B=np.concatenate([-b[:0:-1],b]); return -np.convolve(A,B)[2*N:3*N+1]
def F(x,e,h1,N):
    n,c,d,s=setup(e,N); k0,b=x[0],x[1]; h=np.concatenate([[0,h1],x[2:]]); be=1+e*e*b
    C=c*h;D=d*h;S=s*h; q=mul(C,C,N)+mulodd(D,D,N)
    r=(2*C-2*be*S)/e**2+q-4*be*mul(S,C,N)-2*be*e*e*mul(S,q,N)+k0*(2*e*e*C+e**4*q); r[0]+=k0
    return r
def newton(x,e,h1,N,it=30):
    for i in range(it):
        f=F(x,e,h1,N); J=np.empty((N+1,N+1),complex); 
        for j in range(N+1):
            dx=np.zeros(N+1,complex); t=1e-7*max(1e-3,abs(x[j]),); dx[j]=t; J[:,j]=(F(x+dx,e,h1,N)-F(x-dx,e,h1,N))/(2*t)
        dl=np.linalg.solve(J,f); x=x-dl
        if np.abs(dl).max()<1e-10: return x,True,J
        if not np.isfinite(x).all() or np.abs(x).max()>1e4: break
    return x,False,J
def E2(T): 
    n=np.arange(1,2000); q=np.exp(-2*T*n); return 1-24*np.sum(n*q/(1-q))
def kdv(T,N):
    n=np.arange(1,N+1); S=2/3*n/np.sinh(n*T); return np.concatenate([[6*np.sum(S**2),E2(T)/3],S[1:]]).astype(complex)
if __name__=='__main__':
    for T in map(float,sys.argv[2].split(',')):
        N=int(sys.argv[1]); h1=2/3/np.sinh(T); out=[]
        for D in [float(v) for v in sys.argv[3].split(',')]:
            x=kdv(T,N); ok=True; big=0
            ph=np.linspace(1.50,0,50)
            e0=D*np.cos(ph[0])*np.exp(1j*ph[0])
            xp=x
            for p in ph:
                e=D*np.cos(p)*np.exp(1j*p); xn,ok,J=newton(x,e,h1,N)
                if not ok or np.abs(xn-x).max()>1.5*max(1,abs(x[1])): ok=False;break
                x=xn; big=max(big,abs(x[1]))
            h=np.concatenate([[0,h1],x[2:]]); n,c,d,s=setup(D,N)
            out.append((D,'ok' if ok else f'x@{p:.2f}',round(x[1].real,4),'maxb %.3g'%big,'tail %.0e'%abs(c[-1]*h[-1]),'crest %.3f'%((D*D*(s*h)[1:].sum()*2).real) if ok else ''))
        print('T',T); [print('  ',o) for o in out]
