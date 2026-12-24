"""Self-similar core of the far field (illustration, not part of a proof).
(q/2) W'' - (i/2)(z W)' + (n/2) W - |W|^2 W = 0,  W ~ c |z|^(-1-in) as z -> -infinity
(no radiative part exp(i z^2/2q) there).  Expected: |W|^2 -> K = c^2/(n q) as z -> +infinity,
and at finite z |W|^2 = K/(1+p^-2), z = sqrt(nq)(p-1/p)."""
import numpy as np
from scipy.integrate import solve_ivp
def run(n,K,q=1.0,Z0=60.,Z1=60.):
    c=np.sqrt(K*n*q); s=1j*n
    # Taylor data in t:  w = sum t^l f_l(Y), Y<0;  at t=1.  f_l = c_l |Y|^(-1-in-2l)
    N=8; cl=[c+0j]
    for l in range(N):
        a=1+s+2*l
        lin=-0.5*q*a*(a+1)*cl[l]
        non=sum(cl[i]*cl[j]*np.conj(cl[l-i-j]) for i in range(l+1) for j in range(l+1-i))
        cl.append((lin+non)/(1j*(l+1)))
    z=-Z0*np.sqrt(n*q)/4
    r=abs(z); W=sum(cl[l]*r**(-1-2*l)*np.exp(-s*np.log(r)) for l in range(N))
    dW=sum(cl[l]*(1+s+2*l)*r**(-2-2*l)*np.exp(-s*np.log(r)) for l in range(N))
    def f(z,y):
        W,V=y; return [V,(2/q)*(0.5j*(W+z*V)-0.5*n*W+abs(W)**2*W)]
    z1=Z1*np.sqrt(n*q)/4
    return solve_ivp(f,(z,z1),[W,dW],method='DOP853',rtol=1e-10,atol=1e-12,dense_output=True),z,z1
for n in (5,10,20,40):   # n is called sigma in the paper; for n=5, K=2 the solution blows up
    for K in (0.5,2.0):
        sol,z,z1=run(n,K); zz=np.linspace(z,z1,20001); W=sol.sol(zz)[0]
        p=(zz/np.sqrt(n)+np.sqrt(zz**2/n+4))/2
        pred=K/(1+p**-2); err=np.max(np.abs(abs(W)**2-pred))/K if sol.success else np.nan
        far=zz>0.8*z1; m=abs(W[far])**2
        if not sol.success: print(f"n={n:3d} K={K}: blow-up near z={sol.t[-1]:.2f}"); continue
        print(f"n={n:3d} K={K}: ok={sol.success} max| |W|^2-WKB |/K={err:.2e}  K/n={K/n:.2e}  far mean/K={m.mean()/K:.5f} ripple/K={(m.max()-m.min())/2/K:.1e}")
