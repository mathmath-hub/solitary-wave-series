"""Checks for cubic.tex: the R_k table, the two-roots symmetry, the k=1,2 examples, the k<=2 cubic, and Lemma (katz) on random P, f."""
import sys; sys.dont_write_bytecode=True
import random
from fractions import Fraction as F
from universal_q import R,mul
from base_curve_modp import add,mul as pm,der
tex=open('../cubic.tex').read()
K=8; Z={c:R(c,K) for c in (1,-1)}
def t(x): 
    if x.denominator==1: return "$%d$"%x
    n,d=abs(x.numerator),x.denominator
    return "$%s\\frac%s%s$"%("-" if x<0 else "",str(n) if n<10 else "{%d}"%n,str(d) if d<10 else "{%d}"%d)
for c,name in ((1,"$R_k(1)$"),(-1,"$R_k(-1)$")):
    row=[l for l in tex.splitlines() if l.startswith(name)][0]
    cells=[x.replace(r"\\[3pt]","").strip() for x in row.split("&")[1:]]
    print(name,cells==[t(x) for x in Z[c][0]])
a,b,c=Z[1][1:]; r=[-x for x in Z[-1][0]]; r2=mul(r,r)
print("root near -1:",all(p-q+2*s+u==0 for p,q,s,u in zip(mul(a,r2),mul(r2,r2),mul(b,r),c)))
print("a,b,c symmetric:",a==Z[-1][1],[-x for x in b]==Z[-1][2],c==Z[-1][3])
inv=lambda x,p:x.numerator*pow(x.denominator,-1,p)%p
print("p=5:",inv(5*F(-1,120),5),24*-1%5," p=7:",inv(7*F(37,4480),7),24%7)
for ch in (1,-1):   # cubic u^3-u+2chi s, s=tau/(1-tau)
    z=Z[ch][0];s=[F(0)]+[F(1)]*(K-1);q=[x-y+2*ch*w for x,y,w in zip(mul(mul(z,z),z),z,s)]
    print("cubic: first nonzero order",next(i for i,x in enumerate(q) if x))
ok=True
for p in (5,7,11):
    m=(p-1)//2;h2=(p+1)//2
    for _ in range(40):
        P=[random.randrange(p) for _ in range(random.randint(2,7))];f=[random.randrange(p) for _ in range(random.randint(1,6))]
        g=f
        for _ in range(m): d=der(g,p);g=add(pm(der(d,p),P,p),pm(d,der(P,p),p),h2,p)
        Pm=[1]
        for _ in range(m):Pm=pm(Pm,P,p)
        def S(f):
            q=pm(f,Pm,p);o=[0]
            for n in range(p-1,len(q),p): o=add(o,[0]*(n-p+1)+[1],q[n],p)
            return o
        rhs=add(pm(S([1]),f,p),S(f),-1,p)
        ok&=not any(add(g,rhs,-1,p))
print("Lemma katz, 120 random cases:",ok)
