"""Table for the behaviour above and below a clean wave. Not part of the proof.

usage: python two_sides.py EPS FACTOR T
Starts from FACTOR times the clean wave and reads omega from the mass in |x|<10."""
import sys
import numpy as np
from scipy.fft import fft,ifft
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from cubic_quintic import lam
from capture import family,scale,G
e,c,T=map(float,sys.argv[1:4])
ws=np.linspace(.6,1.0,17); F=[family(e,w) for w in ws]; S=CubicSpline(ws,[f[0] for f in F]); M=CubicSpline(ws,[f[1] for f in F])
z=[brentq(S,a,b) for a,b in zip(ws[:-1],ws[1:]) if S(a)*S(b)<0]; w=max(z)
a1,e1=scale(e,w); _,_,_,u,k=lam(e1,G*w,h=.07,kmax=18.,full=True)
L=50.;n=900;dt=1e-3;x=(np.arange(n)-n//2)*L/n;y=np.sqrt(w/a1)*x
psi=np.where(abs(y)<20,c*np.sqrt(w)*(np.cos(np.outer(y,k))@u)*(k[1]-k[0]),0)+0j
q=2*np.pi*np.fft.fftfreq(n,L/n);H=np.exp(-.5j*((1+q*q)*(1-(e*q)**2)-1)*dt)*(abs(q)<1.9/e)
A=np.exp(-dt*14/e*(np.maximum(0,abs(x)-.28*L)/(.22*L))**3);m=abs(x)<10
def rd(v): return brentq(lambda t:M(t)-v,.6,1.) if M(.6)<v<M(1.) else float('nan')
out=[]
for i in range(int(T/dt)+1):
    if i%int(T/dt/8)==0: out.append((round(i*dt),round(rd((abs(psi[m])**2).sum()*L/n),4)))
    psi=ifft(H*fft(psi));a=abs(psi)**2;psi=ifft(H*fft(psi*np.exp(1j*dt*(a-G*a*a))*A))
print(f'eps={e} omega_*={z} c={c}',out)
