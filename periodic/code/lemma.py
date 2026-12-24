"""Lower bounds of Lemma 5 (interval arithmetic, arb). F(z)=cosh z - sinh z/z=(z²/3)Π(1+z²/y_j²).
|1+z²/y_j²| increases with Re z for Re z>=0, which reduces the claims to one variable on the imaginary axis.
(1) for y>=2: |cos y - sin y/y| >= C0·(distance to the nearest root y_j), C0=0.34
(2) for |z|=r<=2, Re z>=0: |3e^{-z}F(z)/z²| >= 0.95 times its value at the real end of the ring"""
from flint import arb,acb,ctx
import math
ctx.dps=30
def B(a,b): return arb((a+b)/2,(b-a)/2*1.0000001+1e-15)
f=lambda y:y.cos()-y.sin()/y
# roots
roots=[]
for j in range(1,14):
    y=math.pi*(j+.5)
    for _ in range(50): y=y-(math.cos(y)-math.sin(y)/y)/(-math.sin(y)-math.cos(y)/y+math.sin(y)/y**2)
    roots.append(y); assert (f(arb(y)-1e-9)*f(arb(y)+1e-9))<0
C0=0.34; bad=0; cnt=0
# y in [2, midpoint(y12,y13)]: mean value theorem within 0.05 of a root (|f'|>=C0), directly elsewhere
def d(y): return -y.sin()-y.cos()/y+y.sin()/y**2
end=(roots[11]+roots[12])/2; h=0.001; k=0
while 2+k*h<end:
    a=2+k*h;b=a+h;k+=1; Y=B(a,b); m=min(roots,key=lambda q:abs(q-(a+b)/2)); 
    if abs((a+b)/2-m)<0.05: ok=abs(d(Y))>C0
    else: ok=(abs(f(Y))-C0*(abs(arb((a+b)/2)-m)+h+1e-8))>0
    cnt+=1; bad+=(not ok)
print('(1) y<=%.1f'%end,'intervals',cnt,'failed',bad)
print('   large y: f=√(1+1/y²)cos(y+φ), distance to the nearest root <=π/2+0.01, concavity of |cos| gives ratio >=2/π·0.98=0.62>0.34')
def g(z): # series of 3 e^{-z}F/z^2
    s=acb(0);p=acb(1);c=arb(1)/3;w=z*z
    for i in range(0,16): s+=p*c;p*=w;c=c*(2*i+4)/((2*i+2)*(2*i+4)*(2*i+5))
    e=arb(0,1e-25); s+=acb(e,e)      # truncation: for |z|<=2.1 the terms i>=16 with coefficients (2i+2)/(2i+3)! sum to less than 1e-27
    return 3*(-z).exp()*s
bad=cnt=0
nr,na=240,320
for i in range(nr):
    r0,r1=2*i/nr,2*(i+1)/nr; lo=(g(acb(arb(r1))).real*arb('0.95'))
    for j in range(na):
        t=B(math.pi/2*j/na,math.pi/2*(j+1)/na); z=acb(B(r0,r1)*t.cos(),B(r0,r1)*t.sin()); cnt+=1
        if not abs(g(z))>lo: bad+=1
print('(2) cells',cnt,'failed',bad)

# (3) the part |Im z|<=2 of (i): |F(z)/z²|>=0.217 for |z|=2, Re z>=0 (extends to |z|>=2, |Im z|<=2 by monotonicity in Re z)
bad=0; M=20000
for j in range(M):
    t=B(math.pi/2*j/M,math.pi/2*(j+1)/M); z=acb(2*t.cos(),2*t.sin()); s=acb(0);p=acb(1);c=arb(1)/3;w=z*z
    for i in range(0,18): s+=p*c;p*=w;c=c*(2*i+4)/((2*i+2)*(2*i+4)*(2*i+5))
    e=arb(0,1e-25); s+=acb(e,e)      # terms i>=18
    bad+=(not abs(s)>arb('0.217'))
print('(3) arcs',M,'failed',bad)
