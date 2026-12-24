"""Lemma on the spectrum of the limit problem.
(A) check of the identity S^2 L+L- = M+M- S^2 at three points (symbolic derivatives)
(B) PART OF THE PROOF: the two one-variable inequalities for g=1/10, l=tanh x, in interval arithmetic:
    F1=1/2-rho/2-rho(x+T)^2/(2-rho/2)>0,  F2=1/6-rho/6-rho(x/3+T)^2/(2+rho/2)>0,  T=tanh x"""
from mpmath import iv, mpf
import sympy as sp
X=sp.symbols('x',real=True); g=sp.Rational(1,10); b=sp.sqrt(1-sp.Rational(16,3)*g)
u=sp.sqrt(4/(1+b*sp.cosh(2*X))); w=sp.exp(-X**2/3)*(1+X); lu=sp.diff(sp.log(u),X)
S=lambda f:sp.diff(f,X)-lu*f
D2=lambda f:-sp.diff(f,X,2)+f
Lp=lambda f:D2(f)-(3*u**2-5*g*u**4)*f
Lm=lambda f:D2(f)-(u**2-g*u**4)*f
Mp=lambda f:D2(f)-g*u**4*f/3
Mm=lambda f:D2(f)+g*u**4*f
A=S(S(Lp(Lm(w)))); B=Mp(Mm(S(S(w))))
for v in ('0.3','1.1','-0.7'):
    print('identity',v,sp.N(A.subs(X,sp.Rational(v)),20),sp.N(B.subs(X,sp.Rational(v)),20))
iv.dps=20
bb=iv.sqrt(iv.mpf(7)/15)
def F(lo,hi):
    c=lambda t:(iv.exp(2*t)+iv.exp(-2*t))/2
    clo,chi=c(iv.mpf(lo)),c(iv.mpf(hi)); ch=iv.mpf([clo.a,chi.b])
    t=lambda s:1-2/(iv.exp(2*s)+1); T=iv.mpf([t(iv.mpf(lo)).a,t(iv.mpf(hi)).b]); x=iv.mpf([lo,hi])
    r=iv.mpf('1.6')/(1+bb*ch)**2
    return iv.mpf(1)/2-r/2-r*(x+T)**2/(2-r/2), iv.mpf(1)/6-r/6-r*(x/3+T)**2/(2+r/2)
n=0; m1=m2=9.0
def rec(a,b_):
    global n,m1,m2
    f1,f2=F(a,b_)
    if f1.a>0 and f2.a>0: n+=1; m1=min(m1,float(f1.a)); m2=min(m2,float(f2.a)); return
    assert b_-a>1e-6,(a,b_); c=(a+b_)/2; rec(a,c); rec(c,b_)
for i in range(16): rec(i/4,(i+1)/4)
print('[0,4]: verified on',n,'intervals; smallest lower bounds',m1,m2)
# x>=4: rho<=1.6*4/(b^2 e^{4x}), (x+1)^2 e^{-4x} decreases
r=iv.mpf('6.4')/(bb**2*iv.exp(iv.mpf(16)))
print('tail x>=4:', (iv.mpf(1)/2-r/2-r*25/(2-r/2)).a>0, (iv.mpf(1)/6-r/6-r*25/(2+r/2)).a>0)
