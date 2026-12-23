import sympy as sp
x,e=sp.symbols('x e'); u=sp.Rational(3,2)/sp.cosh(x/2)**2
d=lambda n: sp.diff(u,x,n)
E=(1+e**2)*u-d(2)-e**2*d(4)-u**2-e**2*(5*u**2-sp.Rational(10,3)*u**3)
print('residual =',sp.simplify(E.rewrite(sp.exp)))
k=sp.symbols('k',positive=True); print('real resonance k =',sp.solve(1+e**2+k**2-e**2*k**4,k))
