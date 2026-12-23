"""Is there a real resonance, that is, does c^2(z) return to its long-wave value c^2(0) for some z>0? g=1. (scan on a grid)"""
import numpy as np
z=np.linspace(1e-2,200,400000); th=np.tanh
def has(c2,c0): 
    d=c2-c0; return bool(np.any(d[1:]*d[:-1]<0))
print('surface tension B (threshold 1/3)',[(B,has((1+B*z*z)*th(z)/z,1)) for B in (0.01,0.2,0.32,0.34,0.5)])
print('elastic plate kappa (no surface tension)',[(k,has((1+k*z**4)*th(z)/z,1)) for k in (0.001,0.1,1,10)])
r1,r2,h1,h2=1.0,0.8,1.0,2.0
c0=(r1-r2)/(r1/h1+r2/h2); Ts=(r1-r2)*(r1*h1+r2*h2)/(3*(r1/h1+r2/h2))
print('two layers, rigid lid, interfacial tension T*=%.5f'%Ts,[(f,has((r1-r2+f*Ts*z*z)/(r1*z/th(z*h1)+r2*z/th(z*h2)),c0)) for f in (0,0.5,0.95,1.05,2)])
# two layers, free surface: (r1 cothA cothB + r2) w^4 - r1 k(cothA+cothB) w^2 + (r1-r2)k^2=0, c^2=w^2/k^2
A,B=1/th(z*h1),1/th(z*h2); a=r1*A*B+r2; b=r1*(A+B); q=r1-r2
D=np.sqrt(b*b-4*a*q); fast=(b+D)/(2*a)/z; slow=(b-D)/(2*a)/z
H=h1+h2; d=np.sqrt(H*H-4*q/r1*h1*h2); c0s,c0f=(H-d)/2,(H+d)/2
print('two layers, free surface: does a short surface wave match the squared internal speed %.4f?'%c0s,has(fast,c0s),' and for the surface solitary wave?',has(fast,c0f) or has(slow,c0f))
