"""Size of the waves at ε*(T)=min(T/4,1), in physical lengths divided by the mean depth. Not part of the proof."""
import numpy as np; from box import *
from scipy.special import ellipk
for T in (1,1.25,1.5,2,3,4,5,6):
    D=min(T/4,1); h=2/3/np.sinh(T); N=40 if T<2 else 24; x=start(h,N); p=0
    for q in np.linspace(0,1,21)[1:]: x=x*np.r_[1,1,np.exp(np.arange(2,N+1)*(q-p)*D)];p=q; x,g=newton(q*D,h,x,N,True)
    H=np.r_[0,h,(x[2:]*np.exp(-np.arange(2,N+1)*D))].real; n=np.arange(N+1); X=np.linspace(0,2*np.pi,2000,endpoint=False)
    y=1+2*D*D*np.cos(np.outer(X,n))@(H*np.sinh(n*D)/np.where(n>0,n*D,1)); xX=1+2*D*D*np.cos(np.outer(X,n))@(H*np.cosh(n*D))
    d=(y*xX).mean(); lam=2*np.pi/D; q=np.exp(-T); th3=1+2*sum(q**(k*k) for k in range(1,30)); th2=2*sum(q**((k+.5)**2) for k in range(30)); m=(th2/th3)**4
    print(f'T={T} m={m:.6f} eps*={D} ok={g} height/depth={(y.max()-y.min())/d:.3f} wavelength/depth={lam/d:.1f} crest/depth={(y.max())/d:.3f} height/wavelength={(y.max()-y.min())/lam:.3f}')
