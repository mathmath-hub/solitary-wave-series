"""Check of the linear estimate for small waves. python3 smallcert.py A|B k K
Region: the sector |ε|<=e0, φ1<=arg ε<=φ2. Every quantity below is analytic in ε there, so only the boundary is checked."""
import sys,json,time,os,numpy as np
from ball import *; import ball as Q
from resid import qpolys
from ser import bern,fact
from fractions import Fraction as Fr
CASE=dict(A=dict(psi=.3,p1=0.,p2=np.pi/2),B=dict(psi=0.,p1=-.1,p2=.1))
P=4; a_=.3; E0=.3; KK=10.; n=int(os.environ.get('NN','2000')); h=KK/n; DEL=float(os.environ.get('DEL','.008'))
PIa=arb.pi(); Ar=lambda q:arb(q.numerator)/arb(q.denominator)
QS=[[Ar(c) for c in q] for q in qpolys(P)]
NT=26; Be=bern(2*NT+2); TT_=[Ar(Fr(2**(2*j))*Be[2*j]/fact(2*j)) for j in range(NT)]; XX=[Ar(-Fr(2**(2*j)-2)*Be[2*j]/fact(2*j)) for j in range(NT)]     # z coth z, x/sinh x
def ser_(cf,z,cap):                                                            # Σ c_j z^{2j} and derivative, |c_j|<=2.2/π^{2j}
    w=z*z; s=acb(0); d=acb(0)
    for j in range(NT-1,0,-1): s=(s+cf[j])*w; d=d*w+2*j*cf[j]
    d=d*z; s=s+cf[0]; b=abs(z)/PIa; b=arb(float(b.upper())*(1+1e-12)); t=arb('2.3')*b**(2*NT)/(1-b*b); t2=t*(2*NT+4)/PIa/b if b>0 else t
    e=lambda x,r:x+acb(arb(0,float(r.upper())),arb(0,float(r.upper()))); return e(s,t),e(d,t2/(1-b*b))
def pf(z):
    if isbox(z) and float(abs(z).upper())<4.: q,d=qf(z); return 1+z*z*q,2*z*q+z*z*d
    if float(abs(z).upper())<1.2: return ser_(TT_,z,0)
    q=(-2*z).exp(); c=1+2*q/(1-q); return z*c,c-4*z*q/((1-q)*(1-q))
def f0(k):
    x=k*PIa
    if float(abs(x).upper())<1.2: s,d=ser_(XX,x,0); return s*2/PIa,d*2
    s=x.sinh(); return 2*k/s,2/s-2*x*x.cosh()/(s*s)
def f12(k,e):
    w=k*k; e2=e*e; q=acb(0); q1=acb(0); qe=acb(0)
    for m in range(P,-1,-1):
        v=acb(0); v1=acb(0)
        for c in QS[m][::-1]: v1=v1*w+v; v=v*w+c
        q=q*e2+v; q1=q1*e2+v1
        if m>0: qe=qe*e2+2*m*v
    qe=qe*e; f,fd=f0(k); g=q*f; g1=2*k*q1*f+q*fd; ge=qe*f; p,pd=pf(e*k); return g,g1,ge,p*g,e*pd*g+p*g1,k*pd*g+p*ge
def beta(e): J=acb(0,1); p,d=pf(J*e); return p,J*d                             # ε cot ε = p(iε)
QC=TT_[1:]+[arb(0)]
_np2=[(PIa*m)**2 for m in range(1,7)]; _tl=[arb(2*j).zeta()/PIa**(2*j)-sum((1/x**j for x in _np2),arb(0)) for j in range(1,10)]                   # Σ_{m>6}(mπ)^{-2j}
def isbox(z): return float(z.real.rad())+float(z.imag.rad())>1e-15
def qf(z):                                                                      # q(z)=(z coth z-1)/z²=Σ 2/(z²+m²π²) and q'
    u=float(abs(z).upper())
    if isbox(z) and u<4.:                                                       # partial fractions: tight on boxes
        w=z*z; q=acb(0); d=acb(0); e=lambda r:acb(arb(0,float(r.upper())),arb(0,float(r.upper())))
        for x in _np2: t=1/(w+x); q=q+2*t; d=d+t*t
        y=arb(u)**2; r=y/(PIa*7)**2; W=acb(1)
        for j in range(8): q=q+2*(-1)**j*_tl[j]*W; d=d+(-1)**j*(j+1)*_tl[j+1]*W; W=W*w
        q=q+e(2*_tl[0]*r**8/(1-r)); d=d+e(_tl[1]*10*r**8/(1-r)**2); return q,-4*z*d
    if u<1.2: return ser_(QC,z,0)
    p,d=pf(z); return (p-1)/(z*z),(d-2*(p-1)/z)/(z*z)
def Hf(k,e):                                                                    # H=(p(εk)-β)/ε²=k²q(εk)+q(iε), H_k, H_ε, β, β'
    q,d=qf(e*k); J=acb(0,1); qb,db=qf(J*e); k2=k*k; return k2*q+qb,2*k*q+k2*e*d,k2*k*d+J*db,1-e*e*qb,-2*e*qb-e*e*J*db
def Mc(k,e): H=Hf(k,e); return H[3]/H[0],pf(e*k)[0]                             # M=βε²/(p-β)=β/H
def Mb(kc,kb,ec,eb,hk,he):
    """bounds of |M|,|M_k|,|M_ε|,|p|,|p_k|,|p_ε| for k,ε in the boxes; H by the mean value theorem from the centre"""
    Hc=Hf(kc,ec)[0]; H,Hk,He,b,b1=Hf(kb,eb); hk=arb(hk); he=arb(he); d=abs(Hc)-hk*abs(Hk)-he*abs(He); d=arb(float(d.lower())); assert d>0; N=abs(b); pc,_=pf(ec*kc); _,pd=pf(eb*kb); dk=abs(eb*pd); de=abs(kb*pd)
    return [float(x.upper())*(1+1e-14) for x in (N/d,N*abs(Hk)/(d*d),abs(b1)/d+N*abs(He)/(d*d),abs(pc)+hk*dk+he*de,dk,de)]
U_=lambda z:float(abs(z).upper())*(1+1e-14)
class Cert:
    def __init__(s,case):
        c=CASE[case]; s.__dict__.update(c); s.r=acb(arb(0),-arb(s.psi)).exp(); s.x=[arb(h)*(2*i+1)/2 for i in range(n)]; s.kc=[s.r*x for x in s.x]; s.dc=[s.r*(arb(h)*m) for m in range(2*n)]
        s.kb=[s.r*arb(float(x.mid()),h/2*(1+1e-9)) for x in s.x]; s.db=[s.r*arb(h*m,h*(1+1e-9)) for m in range(2*n)]
        i=np.arange(n); s.I=np.abs(i[:,None]-i[None,:]); s.J=i[:,None]+i[None,:]+1
        x=(i+.5)*h; r=np.exp(-1j*s.psi); k=r*x; S0=lambda d:np.where(d==0,2/(3*np.pi),2/3*(r*d)/np.sinh(np.pi*np.where(d==0,1,r*d)))*1.; G0=r*(9/(1+k*k))[:,None]*(S0(s.I*h)+S0(s.J*h)); s.R=np.linalg.solve(np.eye(n)-h*G0,G0)
        s.aR=np.abs(s.R)*(1+1e-14); s.Wh=1+a_*(i+1)*h*(1+1e-14); s.Wl=1+a_*i*h; s.colR=h*(s.Wh@s.aR)/s.Wl*(1+1e-11)
    def cell(s,ec,dl):
        ebx=acb(arb(ec.real,dl),arb(ec.imag,dl)); ecb=acb(ec.real,ec.imag); r=fa([s.r])[0]
        c=[Mc(k,ecb) for k in s.kc]; Mm=fa([t[0] for t in c]).reshape(n,1); pc=fa([t[1] for t in c]); b=np.array([Mb(kc,k,ecb,ebx,h/2*(1+1e-9),dl*2**.5*(1+1e-9)) for kc,k in zip(s.kc,s.kb)]).T
        d=[f12(k,ecb) for k in s.dc]; F1=fa([t[0] for t in d]); F2=fa([t[3] for t in d]); q=np.array([[U_(z) for z in f12(k,ebx)] for k in s.db]).T
        assert np.isfinite(b).all() and np.isfinite(q).all()
        ps=pc.reshape(n,1)+pc.reshape(1,n); G=Mm*(ps*(F1[s.I]+F1[s.J])+F2[s.I]+F2[s.J])*r
        M,Mk,Me,p,pk,pe=b; Pp=p[:,None]+p[None,:]; g=[q[l][s.I]+q[l][s.J] for l in range(6)]; m=M[:,None]
        E=(Mk[:,None]*(Pp*g[0]+g[3])+m*((pk[:,None]+pk[None,:])*g[0]+2*(Pp*g[1]+g[4])))*(h/2)+dl*2**.5*(Me[:,None]*(Pp*g[0]+g[3])+m*((pe[:,None]+pe[None,:])*g[0]+Pp*g[2]+g[5])); E*=1+1e-12
        RG=mm(B(s.R),G)*h; T=B(s.R)-G-RG; Z=up(abs(T))+(E+h*(s.aR@E))*(1+1e-11); col=h*(s.Wh@Z)/s.Wl*(1+1e-11); Ec=h*(s.Wh@(E+h*(s.aR@E)))/s.Wl
        return float(col.max()),float(M.max()),float(Ec.max()),h*float(np.argmax(col))
    def cells(s,dl):
        """points of the boundary at distance <=2dl"""
        arc=lambda R,t0,t1:[R*np.exp(1j*(t0+(t1-t0)*(i+.5)/N)) for N in [int(np.ceil(R*(t1-t0)/(1.98*dl)))] for i in range(N)]
        ray=lambda t:[E0*(i+.5)/N*np.exp(1j*t) for N in [int(np.ceil(E0/(1.98*dl)))] for i in range(N)]
        if s.p1==-s.p2: return arc(E0,0,s.p2)+ray(s.p2)                          # symmetric under conjugation (ψ=0)
        return arc(E0,s.p1,s.p2)+ray(s.p1)+ray(s.p2)
if __name__=='__main__':
    case,k,K=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); t=time.time(); s=Cert(case); L=s.cells(DEL); print('cells',len(L),'|R|',s.colR.max(),'|R| beyond 8',s.colR[int(8/h):].max(),'%.0fs'%(time.time()-t),flush=True)
    for j in range(k,len(L),K):
        t=time.time(); q=s.cell(complex(L[j]),DEL); print(json.dumps(dict(j=j,e=[L[j].real,L[j].imag],q=q[0],M=q[1],E=q[2],at=q[3],t=round(time.time()-t))),flush=True)
