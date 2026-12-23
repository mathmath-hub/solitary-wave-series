r"""The cubic form of the inner equation reproduces the leading coefficients of the original
equation (exact rationals).
"""
from fractions import Fraction as Q
from math import factorial as f
M=12
def mul(a,b):
    r=[Q(0)]*(M+1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if y and i+j<=M: r[i+j]+=x*y
    return r
def der(a,k):
    for _ in range(k): a=[Q(0)]+[-i*a[i] for i in range(M)]
    return a
def lin(*t): return [sum(c*a[i] for c,a in t) for i in range(M+1)]
def ops(g):
    c=lin(*[(Q((-1)**j,f(2*j)),der(g,2*j)) for j in range(M//2+1)])
    s=lin(*[(Q((-1)**j,f(2*j+1)),der(g,2*j)) for j in range(M//2+1)])
    d=lin(*[(Q((-1)**j,f(2*j+1)),der(g,2*j+1)) for j in range(M//2+1)])
    return c,s,d
def res(g):
    c,s,d=ops(g);e=lin((1,mul(c,c)),(1,mul(d,d)))
    return lin((2,s),(-2,c),(-1,e),(4,mul(s,c)),(2,mul(s,e)))
g=[Q(0)]*(M+1);g[2]=Q(-4,3)
for n in range(2,5):
    r0=res(g)[2*n+2];g[2*n]=Q(1);r1=res(g)[2*n+2];g[2*n]=-r0/(r1-r0)
r=res(g);assert all(r[i]==0 for i in range(11)),r
c,s,d=ops(g);u=lin((-2,s));T=[Q(0)]*(M+1);p=u
for k in range(1,7): T=lin((1,T),(Q((-1)**(k+1),2*k),p));p=mul(p,u)
print('g',[str(g[2*n]) for n in range(1,5)]);a=[T[2*n] for n in range(1,5)];print('a',[str(x) for x in a])
assert a==[Q(4,3),Q(-20,3),Q(16252,405),Q(-223169,216000)*256];print('OK: a1..a4 agree')
