"""Checks the equations for the two branches (alpha, beta) against the profile equation, by automatic algebra."""
import sympy as sp
p,s=sp.symbols('p sigma',positive=True)
ar,ai,br,bi=sp.symbols('ar ai br bi',real=True)
A=ar+sp.I*ai; B=br+sp.I*bi; I=sp.I
N=sp.Symbol('N')               # N=(2/sigma)|W|^2 W
S=p+1/p; z=p-1/p; dz=1+p**-2   # d zeta/dp
dA=dz*(I*s*p*A+(A/(1+p**2)+p**2*B/(1+p**2))/S-I*s*N/S)
dB=dz*(-I*s*B/p-(A/(1+p**2)+p**2*B/(1+p**2))/S+I*s*N/S)
W=A+B; U=p*A-B/p
print(sp.simplify(dA+dB-dz*I*s*U))
print(sp.simplify(A+p*dA+B/p**2-dB/p-dz*(I*s*(z*U+W-N)+W)))
# gauge cancellation in the equation for beta: general f(|z|^2)z
r1,r2,u=sp.symbols('r1 r2 u',real=True); g,al,ta=sp.symbols('g al ta',real=True)
def f(a,b): m=a*a+b*b; return ((m-g*m*m)*a,(m-g*m*m)*b)
# Im D^2 f(u)[rho, i al u]
im=sp.diff(f(u+ta*r1,ta*r2+sp.Symbol('q')*al*u)[1],ta,sp.Symbol('q')).subs({ta:0,sp.Symbol('q'):0})
Vp=sp.diff(f(u,0)[0],u); Vm=u**2-g*u**4
print(sp.simplify(im-al*(Vp-Vm)*r1))
