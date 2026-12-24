"""Nonlocal examples with B=0.30, 0.25 on two grids, then the zeros of lambda for the "ode" case with g=0.2."""
from quadratic_cubic import *
for name,B,g in (('nonlocal',0.30,-0.1),('nonlocal',0.25,-0.1)):
    P,d,z1,Dp=models(name,B); L,pos=Lam(d,z1,Dp,g); al=np.arccosh(1/np.sqrt(1+9*g))
    print(f'\nB={B} gamma={g} z1={z1:.5f} Lambda={L:.4f} positive:{pos}')
    for ak in np.arange(2.5,5.1,0.25):
        e=z1/(ak*np.pi/al)
        if e>0.45: continue
        a,k0,_=lam(P,z1,e,g); b,_,_=lam(P,z1,e,g,h=0.04,kmax=20.); m=e*e*np.exp(np.pi*k0)
        print(f'eps={e:.4f} ak0/pi={al*k0/np.pi:.3f} scaled={a*m:+.3f} (other grid {b*m:+.3f}) 2L sin={2*L*np.sin(al*k0):+.3f}')
print('\nzeros (ode, gamma=-0.1, that is g=0.2)')
P,d,z1,Dp=models('ode'); g=-0.1; al=np.arccosh(1/np.sqrt(1+9*g))
F=lambda e:(lambda t:t[0]*np.exp(np.pi*t[1])*e*e)(lam(P,z1,e,g))
for lo,hi,n in ((0.24,0.2573,2),(0.1781,0.1929,3),(0.1362,0.1447,4)):
    r=brentq(F,lo,hi,xtol=1e-7); print(n,f'eps={r:.6f} n*pi*eps/alpha={n*np.pi*r/al:.4f} shift/eps={(al/r-n*np.pi)/r:.3f}')
