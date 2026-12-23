r"""Two layers: Borel sum of the series against waves computed directly by Newton's method.
A numerical check, not part of a proof. Normalised to c=1, beta=g(rho1-rho2)/c^2.
Usage: python two_layer_check.py CASE ORDER    (CASE = 0,1,2,3; see CASES)
"""
import sys, numpy as np, mpmath as mp
from flint import fmpq, fmpq_poly
from math import factorial
mp.mp.dps=60
def series(r1,r2,h1,h2,N):
    W=2*N+6; top=[N+2]; Z=fmpq_poly([0])                      # e^(2n) S^m -> x^(nW+m)
    def cut(p):
        c=p.coeffs(); return fmpq_poly(c[:top[0]*W])
    def mono(n,m,c): return fmpq_poly([0]*(n*W+m)+[c])
    mul=lambda a,b:cut(a*b)
    def D2(p):
        c=p.coeffs(); o=[fmpq(0)]*(len(c)+1)
        for i,x in enumerate(c):
            m=i%W
            if x!=0 and m: o[i]+=m*m*x; o[i+1]-=fmpq(m*(2*m+1),2)*x
        return fmpq_poly(o)
    def dS(p):
        c=p.coeffs(); o=[fmpq(0)]*max(1,len(c))
        for i,x in enumerate(c):
            if i%W: o[i-1]+=(i%W)*x
        return fmpq_poly(o)
    E=mono(1,0,1)
    def cot(h):
        a=[fmpq((-1)**j*h**(2*j),factorial(2*j)) for j in range(N+3)]; b=[fmpq((-1)**j*h**(2*j+1),factorial(2*j+1)) for j in range(N+3)]
        q=[]
        for n in range(N+2): q.append((a[n]-sum((q[i]*b[n-i] for i in range(n)),fmpq(0)))/b[0])
        return q
    be=[r1*x+r2*y for x,y in zip(cot(h1),cot(h2))]
    beta=sum((mono(n,0,b) for n,b in enumerate(be)),Z)
    kap=(r1*h1+r2*h2)/3; G=r1/h1**2-r2/h2**2
    def layer(H,h):
        P=[fmpq_poly([1])]
        for j in range(2*top[0]): P.append(mul(P[-1],H))
        # 1/H
        d=H/h-1; inv=fmpq_poly([1]);t=inv
        for _ in range(top[0]): t=mul(t,-d); inv+=t
        inv=inv/h
        u=fmpq_poly([1])
        for _ in range(top[0]+1):
            s=fmpq_poly([h]);w=u
            for j in range(1,top[0]):
                w=mul(E,D2(w)); s-=mul(P[2*j+1],w)*fmpq((-1)**j,factorial(2*j+1))
            v=mul(s,inv)
            if v==u: break
            u=v
        s=Z;w=u
        for j in range(top[0]):
            s+=mul(P[2*j],w)*fmpq((-1)**j,factorial(2*j)); w=mul(E,D2(w))
        return s
    eta=mono(1,1,kap/G); S2=fmpq_poly([0,0,1,-1])
    for n in range(2,N+1):
        top[0]=n+2
        q1=layer(eta+h1,h1);q2=layer(h2-eta,h2)
        de=dS(eta); sl=1+mul(E,mul(mul(de,de),S2))
        res=mul(sl,mul(q1,q1)*r1-mul(q2,q2)*r2)-(r1-r2)+2*mul(beta,eta)
        c=res.coeffs(); assert all(x==0 for x in c[:(n+1)*W]),n
        R=[-c[(n+1)*W+m]/(2*kap) if (n+1)*W+m<len(c) else fmpq(0) for m in range(W)]
        co=[fmpq(0)]*(n+2)                           # L S^m=(m^2-1)S^m-(m-3/2)(m+2)S^(m+1)
        for m in range(n,0,-1): co[m]=(R[m+1]-((m+1)**2-1)*co[m+1])/(-(fmpq(2*m-3,2))*(m+2))
        assert R[1]==0 and R[0]==0
        eta+=sum((mono(n,m,co[m]) for m in range(1,n+1)),Z)
    c=eta.coeffs()+[fmpq(0)]*W
    return [sum(c[n*W:(n+1)*W],fmpq(0)) for n in range(N+1)],float(kap/G)
def root(r1,r2,h1,h2):
    f=lambda y:(mp.mpf(r1)/h1+mp.mpf(r2)/h2)-r1*y*mp.cot(y*h1)-(r2*y*mp.cot(y*h2) if r2 else 0)
    y=mp.mpf('0.05');s=f(y)
    while 1:
        z=y+mp.mpf('0.01')
        if f(z)*f(y)<0 and abs(f(z)-f(y))<5: return mp.findroot(f,(y,z),solver='anderson')
        y=z
def borel(a,e,y1):
    N=len(a)-1; s0=mp.pi*y1; b=[mp.mpf(int(x.p))/int(x.q)/mp.factorial(2*n)*(4*s0**2)**n for n,x in enumerate(a)]
    c=[mp.mpf(0)]*(N+1); c[0]=b[0]
    for n in range(1,N+1):                         # (w/(1-w)^2)^n = Σ C(n+j... ) w^j
        for j in range(n,N+1): c[j]+=b[n]*mp.binomial(n+j-1,2*n-1)
    def w(s):
        z=(s/s0)**2; r=mp.sqrt(1+z); return (r-1)/(r+1)
    return [mp.quad(lambda t:mp.exp(-t)*mp.polyval(c[:M+1][::-1],w(e*t)),[0,2,5,10,20,40,80,140]) for M in (N,N-3)]
def direct(r1,r2,h1,h2,e,a,LL=38.,n=None):
    r1,r2,h1,h2=map(float,(r1,r2,h1,h2)); L=LL/e; kmax=36*e/np.pi*1.0+0; n=n or int(kmax*L/np.pi)+8
    x=np.arange(n+1)*L/n; k=np.arange(n+1)*np.pi/L; C=np.cos(np.outer(x,k)); Sx=np.sin(np.outer(x,k))
    beta=r1*e/np.tan(e*h1)+r2*e/np.tan(e*h2)
    def par(et,h,sg):                                # psi=sum b_k f_k(Y), Y=h+sg*eta
        Y=(h+sg*et)[:,None];K=k[None,:];d=np.cosh(k*h)[None,:]
        s=np.where(K>0,np.sinh(K*Y)/d,Y); c=np.where(K>0,K*np.cosh(K*Y)/d,1.0)
        return s,c,K*K*s
    et=a/np.cosh(e*x/2)**2; m=n+1
    b1=np.linalg.lstsq(C*par(et,h1,1)[0],h1*np.ones(m),rcond=None)[0]; b2=np.linalg.lstsq(C*par(et,h2,-1)[0],h2*np.ones(m),rcond=None)[0]
    for it in range(40):
        s1,c1,t1=par(et,h1,1);s2,c2,t2=par(et,h2,-1)
        A1=C*s1;A2=C*s2;U1=C*c1;U2=C*c2;V1=-Sx*k*s1;V2=-Sx*k*s2
        u1,u2,v1,v2=U1@b1,U2@b2,V1@b1,V2@b2
        F=np.r_[A1@b1-h1,A2@b2-h2,r1*(u1**2+v1**2)-r2*(u2**2+v2**2)-(r1-r2)+2*beta*et]
        J=np.zeros((3*m,3*m)); I=np.arange(m)
        J[:m,:m]=A1;J[I,2*m+I]=u1;J[m:2*m,m:2*m]=A2;J[m+I,2*m+I]=-u2
        J[2*m:,:m]=2*r1*(u1[:,None]*U1+v1[:,None]*V1);J[2*m:,m:2*m]=-2*r2*(u2[:,None]*U2+v2[:,None]*V2)
        J[2*m+I,2*m+I]=2*r1*(u1*((C*t1)@b1)+v1*((-Sx*k*c1)@b1))+2*r2*(u2*((C*t2)@b2)+v2*((-Sx*k*c2)@b2))+2*beta
        d=np.linalg.solve(J,F); b1-=d[:m];b2-=d[m:2*m];et-=d[2*m:]
        if abs(d).max()<1e-13: break
    return et[0],abs(F).max(),it
def inverse(a,a1,N):
    A=fmpq_poly([x/a[1] for x in a[1:N+1]]); g=[fmpq(0),fmpq(1)]
    inv=[fmpq(1)]
    for n in range(1,N): inv.append(-sum((A[i]*inv[n-i] for i in range(1,n+1)),fmpq(0)))
    I=fmpq_poly(inv);P=I;g=[fmpq(0),fmpq(1)]
    for n in range(2,N+1): P=fmpq_poly((P*I).coeffs()[:N]); g.append(P[n-1]/n)
    return g
CASES={'0':((1,0,1,1),(.7,.8)),'1':((1,.8,1,2),(.25,.3,.35,.4)),'2':((1,.5,1,3),(.3,.35,.4,.45)),'3':((1,.8,2,1),(.2,.25,.3))}
if __name__=='__main__':
    (R1,R2,H1,H2),es=CASES[sys.argv[1]]; N=int(sys.argv[2])
    q=[fmpq(R1),fmpq(round(R2*10),10),fmpq(H1),fmpq(H2)]
    a,a1=series(*q,N); y1=root(R1,R2,H1,H2)
    print('rho2/rho1',R2,'h',H1,H2,'y1',mp.nstr(y1,8),'coefficients',[str(x) for x in a[1:4]])
    for e in es:
        B=borel(a,e,y1); t=[float(x)*e**(2*n) for n,x in enumerate(a)]; ps=np.cumsum(t); j=1+int(np.argmin(np.abs(t[1:])))
        d,rs,it=direct(R1,R2,H1,H2,e,float(B[0]))
        al=d/(float(a[1].p)/float(a[1].q)); g=inverse(a,a1,N) if e==es[0] else g; BI=borel(g,al**.5,y1); tg=[float(x)*al**n for n,x in enumerate(g)]; jj=1+int(np.argmin(np.abs(tg[1:]))); pg=np.cumsum(tg)
        print(f'   inverse series: mu^2 from the directly computed amplitude {mp.nstr(BI[0],14)}  error {float(BI[0])-e*e:.1e} (change with order {float(BI[0]-BI[1]):.0e}) | error of best truncation {pg[jj]-e*e:.1e} (n={jj})')
        print(f' mu={e} Borel sum {mp.nstr(B[0],13)} (change with order {float(B[0]-B[1]):.0e}) direct {d:.12f} (residual {rs:.0e}) difference {float(B[0])-d:.1e} | error of best truncation {ps[j]-d:.1e} (n={j})',flush=True)
