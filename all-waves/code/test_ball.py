"""Test of ball.py: random computations are compared with high precision Arb; the enclosures must always contain the result."""
from ball import *
import ball
rng=np.random.default_rng(0); bad=0; ctx.prec=200
def chk(name,b,ex):
    global bad
    tight=[]
    for m,r,e in zip(b.m.ravel(),b.r.ravel(),ex):
        d=float(abs(e-(acb(m.real,m.imag) if np.iscomplexobj(b.m) else arb(float(m)))).mid()) ; bad+=d>r; tight.append(d/r if r else 0)
    print('%-8s outside %d  max error/radius %.2f'%(name,sum(t>1 for t in tight),max(tight)))
for cx in (0,1):
    n=60; f=lambda *s:rng.normal(size=s)*10.**rng.integers(-6,6,s)+(1j*rng.normal(size=s) if cx else 0); A,C=f(n,n),f(n,n); x,y=f(500),f(500); e=lambda a:[acb(z.real,z.imag) if cx else arb(float(z)) for z in np.ravel(a)]; X,Y=e(x),e(y); bx,by=B(x),B(y)
    chk('+',bx+by,[a+b for a,b in zip(X,Y)]); chk('*',bx*by,[a*b for a,b in zip(X,Y)]); chk('/',bx/by,[a/b for a,b in zip(X,Y)]); z=bx*by/(by+bx)-bx; chk('formula',z,[a*b/(b+a)-a for a,b in zip(X,Y)])
    s=0*X[0]; cs=[]
    for a in X: s+=a; cs.append(s)
    chk('cumsum',bx.cumsum(),cs); chk('sum',bx.sum().reshape(1),[s])
    AA=[e(r) for r in A]; CC=[e(r) for r in C.T]; ex=[sum((p*q for p,q in zip(r,c)),0*X[0]) for r in AA for c in CC]; P=B(A)@B(C); chk('matmul',P,ex)
    w=B(rng.normal(size=300)+(1j*rng.normal(size=300) if cx else 0)); W=e(w.m)
    for nm,F,G in (('sin',ball.sin,lambda t:t.sin()),('exp',ball.exp,lambda t:t.exp()),('sinh',ball.sinh,lambda t:t.sinh())): chk(nm,F(w),[G(t) for t in W])
print('total outside',bad)
