"""Strength of the resonance on the imaginary axis ε=iκ. g_m=κe^{-Tm}G_m (Fourier coefficients on the bottom). The nth coefficient is set to 0,
the equations with |m|<=Y are solved and the forcing Q_n of the nth equation is computed. The proof says Q_n→Q(y1)=-2 y1 R, independent of T. κ is the zero of E_n(κ)."""
import numpy as np,sys
y1=4.493409457909064; R=0.00436479278
def E2(T): k=np.arange(1,4000); q=np.exp(-2*T*k); return 1-24*np.sum(k*q/(1-q))
def solve(T,n):
    b=E2(T)/3; t=y1
    for _ in range(50): 
        k=t/n; be=1-k*k*b; f=be*np.sin(t)/t-np.cos(t); t-=f/np.sin(t)
    k=t/n; be=1-k*k*b; Y=int(1.6*n); m=np.arange(1,Y+1); tm=k*m; c,s,d=np.cos(tm),np.sin(tm)/tm,-np.sin(tm); w=np.exp(-2*T*m)
    def st(A,B,sg,A0=0.,B0=0.):   # A,B: 1..Y, without the factor e^{-Tm}; product times κ; entry 0 is A0,B0 (including κ)
        P=k*np.concatenate([[0.],np.convolve(A,B)])[:Y]
        r=np.correlate(np.concatenate([A,np.zeros(Y)]),B*w,'valid')[1:Y+1]; q=np.correlate(np.concatenate([B,np.zeros(Y)]),A*w,'valid')[1:Y+1]
        P=P+k*sg*(r+q)+A0*B+B0*A; return P, 2*sg*k*k*np.sum(A*B*w)+A0*B0
    def F(x):   # x: κ^{-4} times K=C-1, G_m (m≠n)
        K=x[0]*k**4; G=np.zeros(Y); G[idx]=x[1:]; C,S,D=c*G,s*G,d*G
        q1,z1=st(C,C,1); q2,z2=st(D,D,-1); q,z=q1+q2,z1+z2; sc,zs=st(S,C,1); sq,zq=st(S,q,1,0.,z)
        r=2*(c-be*s)*G+q-4*be*sc-2*be*sq+K*(2*C+q); r0=K+z-4*be*zs-2*be*zq+K*z
        return np.concatenate([[r0/k**4],r[idx]/k**2]), r[n-1]
    idx=np.array([i for i in range(Y) if i!=n-1]); x=np.concatenate([[1.],(-4/3*tm/(1-w))[idx]])
    # start: a few Volterra sweeps from m=1, then Newton's method
    for it in range(60):
        f=F(x)[0]; J=np.empty((len(x),len(x)))
        for j in range(len(x)): h=1e-6*max(1,abs(x[j])); y=x.copy(); y[j]+=h; z=x.copy(); z[j]-=h; J[:,j]=(F(y)[0]-F(z)[0])/(2*h)
        dl=np.linalg.solve(J,f); a=1.0; f0=np.abs(f).max()
        x=x-dl
        if np.abs(dl/(1+np.abs(x))).max()<1e-10: break
    return F(x)[1],it,np.abs(f).max(),k
for T in map(float,sys.argv[1].split(',')):
    p=[]
    for n in map(int,sys.argv[2].split(',')):
        q,it,f,k=solve(T,n); p.append((n,-q/(2*y1*R),it)); 
    print('T',T,' '.join(f'n={n}: {v:.6f}({i})' for n,v,i in p),flush=True)
