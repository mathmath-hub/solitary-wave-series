"""Check for the right region (judge_r.py) in interval arithmetic. The formulas of setup and G are taken directly from the source of judge_r.py; only np is replaced by the functions of ball.
disc (the set of bounds on a disc) was rewritten: for the polynomial quantities (g, θ_P, A_P, A_P K) the Taylor coefficients in z are computed directly, for the others by a DFT."""
import sys,time,types,inspect,textwrap,numpy as np, os
import ball as Q
from ball import B,arb,acb,fa,ta,mm,up,cat,stack
from flint import ctx
C2=2/arb.pi(); PIa=arb.pi()
def ab(x): return arb(float(x))
def J1a(q):                                                                 # J1(x), q=e^{-x} (x>0)
    return C2*(PIa**2/8-(acb(q).polylog(2).real-acb(q*q).polylog(2).real/4))
def J1(x): return arb(0) if x==0 else (-J1(-x) if x<0 else J1a((-x).exp()))
def J2(x): 
    if x==0: return arb(0)
    q=(-x).exp(); return C2*(x*PIa**2/8-arb(3).zeta()*7/8+acb(q).polylog(3).real-acb(q*q).polylog(3).real/8)
def hiA(l): return np.array([float(x.upper())*(1+4*Q.U) if x>0 else max(0.,float(abs(x).upper()))*(1+4*Q.U)+1e-300 for x in l])
def tables(h,n,M=240):
    """Kernel tables. Kb: matrix of averages (enclosure), R, O: upper bounds, Ke: integrals from the edge (enclosure). Same formulas as judge_r.tables, in Arb"""
    near=40; j2=[J2(h*i) for i in range(n+2)]; kb=[2*j2[1]/h]+[(j2[i+1]+j2[i-1]-2*j2[i])/h for i in range(1,n)]; j1=[J1(h*i) for i in range(n+1)]; R=[];O=[]; q=h/M; x=[J1(q*i) for i in range((near+2)*M+1)]
    J=lambda p:x[p] if p>=0 else -x[-p]; sh=4*J1(q/4); Kv=lambda p:(1/(q*max(p,0)/2).tanh()).log()/PIa if p>0 else None; mx=lambda a,b:a.max(b)
    xm=np.array([float(t.mid()) for t in x]); xr=max(float(t.rad()) for t in x)+2**-52; Jm=lambda p:np.sign(p)*xm[np.abs(p)]
    for d in range(near):
        s=np.arange(d*M,(d+1)*M+1); ki=(B(Jm(s),xr)-B(Jm(s-M),xr))/fa([h])[0]; hi=np.maximum(ki.hi()[1:],ki.hi()[:-1]); lo=np.minimum(ki.lo()[1:],ki.lo()[:-1])
        if d==0: hi=np.maximum(hi,float((2*J1(h/2)/h).upper())*(1+1e-15))
        mu=fa([kb[d]/h])[0]; qb=fa([q])[0]; r=B(np.maximum(abs(B(hi)-mu).hi(),abs(B(lo)-mu).hi())).sum()*qb; mid=(B(hi)+B(lo))/2; wd=(B(hi)-B(lo)).sum()*qb/2; b=0.
        # bound for K*(indicator of cell j) minus its average: S is sampled at four steps per cell, the variation between them is added
        for a in range(0,M+1,4): b=max(b,float(abs(B(Jm(s[1:]-a),xr)-B(Jm(s[:-1]-a),xr)-mid*qb).sum().hi()))
        if d>=2: osc=(Kv((d-1)*M)-Kv(d*M+M))*q
        elif d==1: osc=2*J1(q)+(Kv(1)-Kv(2*M))*q
        else: osc=4*J1(q)+2*(Kv(1)-Kv(M))*q
        o=float((B(b)+wd+fa([osc])[0]+fa([4*J1(2*q)])[0]).hi()); r=float(r.hi())
        if d>=2: kp=1/(PIa*(h*(d-1)).sinh()); o=min(o,float((h*h*kp).upper())*(1+1e-15)); r=min(r,float((h*h*kp/2).upper())*(1+1e-15))
        R.append(r);O.append(o)
    for d in range(near,n): kp=1/(PIa*(h*(d-1)).sinh()); R.append(float((h*h*kp/2).upper())*(1+1e-15)); O.append(float((h*h*kp).upper())*(1+1e-15))
    return fa(kb),np.array(R),np.array(O),fa(j1)
def toeB(b): i=np.arange(len(b)); I=np.abs(i[:,None]-i[None,:]); return B(b.m[I],b.r[I])
class NP(types.SimpleNamespace): pass
def shim():
    f=lambda n:lambda x:getattr(Q,n)(x); mn=lambda a,b:B(np.minimum(up(a),up(b))); mxx=lambda a,b:B(np.maximum(up(a),up(b)))
    return NP(cumsum=lambda x:Q.v(x).cumsum(),cosh=f('cosh'),sinh=f('sinh'),pi=Q.PI,minimum=mn,maximum=mxx,sqrt=f('sqrt'),exp=f('exp'),tan=f('tan'),
      diag=lambda x:Q.diag(x) if isinstance(x,B) else np.diag(x),full=lambda n,x:B(np.full(n,Q.v(x).m),np.full(n,Q.v(x).r)))
class ReT(np.ndarray): pass
class Reg:
    def __init__(s,f,g=.2):
        d=np.load(f); s.cg=d['cg'].astype(float); s.cg=s.cg.reshape(len(s.cg),-1); s.c0,s.c1=float(d['c0']),float(d['c1']); s.wc,h,s.Sa,s.Sb,_,s.kap=[float(x) for x in d['arg']]; s.g=g; s.h=h; n=s.n=int(round((s.Sa+s.Sb)/h)); s.ha=ab(h); s.noda=[-ab(s.Sa)+s.ha*i for i in range(n+1)]
        s.cA=d['cA'].astype(float); s.Sbn=s.noda[-1]                              # the right end is -Sa+nh (it may differ from Sb by rounding)
        kb,R,O,j1=tables(s.ha,n); s.Kb,s.R,s.O=toeB(kb),toeB(B(R)),toeB(B(O)); s.Ke=j1[1:]-j1[:-1]; s.colT=Q.PI/4-j1[:n][::-1]; s.colL=Q.PI/4-j1[:n]; s.tm=fa([(PIa*ab(g)/2).tan()/ab(g)])[0]
        i=np.arange(n+1); D=np.minimum(np.abs(i[:,None]-np.arange(n)[None,:]-.5).astype(int),n-1); s.Kn=B(s.Ke.m[D],s.Ke.r[D]); s.Cm=h*(np.tril(np.ones((n,n)),-1)+.5*np.eye(n)); s.pg,s.pA=len(s.cg)-1,len(s.cA)-1
        s.cth=stack([s.Kb@c for c in s.cg]); s.cAK=stack([B(c)@s.Kb for c in s.cA])      # polynomial coefficients of θ_P and A_P K
        import judge_r as J; ns=dict(np=shim(),c=fa([C2])[0],U=Q.U); exec(textwrap.dedent(inspect.getsource(J.Reg.setup)).replace('s.dbg=dict(','s.dbg=dict(dvE=float(dv[-1]),'),ns); s._setup=ns['setup']
    def setup(s,o): return s._setup(s,o)
    def Ta(s,w,p): x=(w-ab(s.c0))/ab(s.c1); a=[acb(1),x]; [a.append(2*x*a[-1]-a[-2]) for k in range(2,p+1)]; return a[:p+1]
    def Tc(s,w0,p):                                                              # [k][m]: coefficient of ζ^m in T_k
        x0,y=(w0-ab(s.c0))/ab(s.c1),1/ab(s.c1); a=[[acb(1)],[x0,acb(y)]]
        for k in range(2,p+1):
            q=[acb(0)]*(k+1)
            for i,t in enumerate(a[-1]): q[i]=q[i]+2*x0*t; q[i+1]=q[i+1]+2*y*t
            for i,t in enumerate(a[-2]): q[i]=q[i]-t
            a.append(q)
        return [(q+[acb(0)]*(p+1-len(q))) for q in a[:p+1]]
    def polysup(s,Tc,C,r):                                                       # Σ_m r^m |Σ_k Tc[k][m] C_k|, C is a B of shape (k, ...)
        p=len(Tc)-1; out=0.; sh=C.shape[1:]; F=C.reshape(p+1,-1)
        for m in range(p+1): t=B(fa([Tc[k][m]*ab(r)**m for k in range(p+1)]).m,fa([Tc[k][m]*ab(r)**m for k in range(p+1)]).r); y=mm(t.reshape(1,-1),F)[0]; out=B(out)+B(y.hi())
        return B(up(out).reshape(sh))
    def disc(s,w0,dl,M=32,ro=None,ro2=None):
        ro=1.5*dl if ro is None else ro; ro2=3*dl if ro2 is None else ro2; n,h=s.n,s.h; K=ab(s.kap); W0=acb(w0.real,w0.imag); hf=fa([s.ha/2])[0]; c=fa([C2])[0]; ze=[(acb(0,2)*PIa*j/M).exp() for j in range(M)]; ws=[W0+ab(ro)*z for z in ze]; r3=.8*ro2
        S1=lambda f:fa([f])[0]; dA,rA,r2A,r3A=ab(dl),ab(ro),ab(ro2),ab(r3); I=np.eye(n)
        # P (at each point)
        ec=[((s.noda[i+1]+s.noda[i])/2+K*W0).exp() for i in range(n)]
        def Pb(r,cell):
            # ratio e^{2τ} of x=e², |τ|<=t. Lower bound of |1+x|: (i) |1+x0|-|x0|(e^{2t}-1), (ii) if A=|arg x0|+2t<π/2, sqrt(1+2y cosA+y²), y=|x0|e^{-2t}. The same for 1/x. P=x^{1/2}(1+x)^{-1/2}=(1+1/x)^{-1/2}, dP/dS=P/(1+x)
            t=K*r+cell*s.ha/2; g2=(2*t).exp(); pu=[];du=[]
            def lowb(x):
                a=abs(x); L=[abs(1+x)-a*(g2-1)]; A=abs(x.arg())+2*t
                if A<PIa/2: y=a/g2; L.append((1+2*y*A.cos()+y*y).sqrt())
                L=[arb(float(q.lower())) for q in L]; return max(L,key=float)
            for e in ec:
                x=e*e; l=lowb(x); lb=lowb(1/x); c_=[]
                if l>0: c_.append(abs(e)*t.exp()/l.sqrt())
                if lb>0: c_.append(1/lb.sqrt())
                p=min(c_,key=lambda q:float(q.upper())); pu.append(p); d_=[]
                if l>0: d_.append(p/l)
                if lb>0: d_.append(p*(1/abs(x))*g2/lb)                         # 1/(1+x)=(1/x)/(1+1/x)
                du.append(min(d_,key=lambda q:float(q.upper())))
            return B(fa(pu).hi()),B(fa(du).hi())
        p_,dpS=Pb(dA,1); P2=Pb(r2A,1)[0]; o={}; o['p']=p_; o['dP']=B((dpS*hf).hi())
        Tg,TA=s.Tc(W0,s.pg),s.Tc(W0,s.pA); cg=B(s.cg); pg=lambda C,r:s.polysup(Tg,C,r)
        o['g']=pg(cg,dl); o['th']=pg(s.cth,dl); dg=B(np.diff(np.pad(s.cg,((0,0),(1,1))),axis=1),np.abs(np.diff(np.pad(s.cg,((0,0),(1,1))),axis=1))*2*Q.U); o['jump']=pg(dg,dl); gB,tB=pg(cg,ro2),pg(s.cth,ro2); snB,coB=B(Q.sinh(tB).hi()),B(Q.cosh(tB).hi())
        cAf=B(s.cA); o['A']=B((s.polysup(TA,cAf,dl)+I).hi()) if False else s.supA(TA,cAf,dl,I); AB=s.supA(TA,cAf,ro2,I); o['AK']=s.supA(TA,s.cAK,dl,s.Kb); KB=s.supA(TA,s.cAK,ro2,s.Kb)
        # samples
        Ps,sns,cos,Vs,iVs,gs,THs=[],[],[],[],[],[],[]
        for w in ws:
            nd=[(x+K*w).exp().asinh() for x in s.noda]; P=fa([(b-a)/s.ha for a,b in zip(nd,nd[1:])]); T=fa(s.Ta(w,s.pg)).reshape(1,-1); g=(T@cg)[0]; th=(T@s.cth)[0]; sn,co=Q.sin(th),Q.cos(th); f=P*sn; V=fa([w.exp()])[0]+3*c*(f.cumsum()*h-f*(h/2)); Ps.append(P);sns.append(sn);cos.append(co);Vs.append(V);iVs.append(V.inv());gs.append(g)
        WD=stack([fa([ze[(-j*k)%M]/M for j in range(M)]) for k in range(M)]); rp=[S1(rA**(-k)) for k in range(M)]
        co_=lambda Y:(lambda Z:B(Z.m/1,Z.r)*cat(rp).reshape((M,1)))(WD@Y.reshape(M,-1))
        al=(rA/r2A)**M/(1-(rA/r2A)**M); f2=S1(al*sum(((dA/r2A)**k for k in range(M)),arb(0))+(dA/r2A)**M/(1-dA/r2A)); al3=(rA/r3A)**M/(1-(rA/r3A)**M); f3=S1(al3*sum(((dA/r3A)**k for k in range(M)),arb(0))+(dA/r3A)**M/(1-dA/r3A))
        dp=cat([S1(dA**k) for k in range(M)])
        def wsum(Cf,p): return B((p.reshape(1,M)@B(Cf.hi().reshape(M,-1)))[0].hi())
        sup=lambda Y,Bd,f=f2:B((wsum(co_(Y),dp)+B(up(Bd))*f).hi())
        VB=S1(abs(W0.exp())*r2A.exp())+3*c*B(s.Cm)@(P2*snB); Cv=co_(stack(Vs)); rr=cat([S1(r3A**k) for k in range(1,M)])
        inf=abs(Cv[0])-(rr.reshape(1,-1)@B(Cv[1:].hi()))[0]-VB*S1(al*sum(((r3A/r2A)**k for k in range(M)),arb(0))+(r3A/r2A)**M/(1-r3A/r2A)); iv3=B(inf.lo()); assert (iv3.m>0).all(),'lower bound of V is negative'
        dv_=(dp[1:].reshape(1,-1)@B(Cv[1:].hi()))[0]; o['dVend']=B(up(dv_)[-1])+B(up(VB)[-1])*f2      # variation of V_P on the disc (last cell)
        a0B=B((c*P2*coB/iv3).hi()); b0B=B((c*P2*snB/(iv3*iv3)).hi()); e0B=B((3*c*P2*coB).hi())
        o['P']=sup(stack(Ps),P2); o['sn']=sup(stack(sns),snB); o['co']=sup(stack(cos),coB); o['iVi']=sup(stack(iVs),1/iv3,f3); r0=[g-c*P*sn*iV for g,P,sn,iV in zip(gs,Ps,sns,iVs)]; o['r0']=sup(stack(r0),gB+c*P2*snB/iv3,f3); b0=[c*P*sn*iV*iV for P,sn,iV in zip(Ps,sns,iVs)]; o['b0']=sup(stack(b0),b0B,f3)
        a0=[c*P*q*iV for P,q,iV in zip(Ps,cos,iVs)]; e0=[3*c*P*q for P,q in zip(Ps,cos)]
        # 1-A(1-L), in blocks of rows
        LB=s.Kb.hi()*a0B.m+up(B(s.Kb.hi()*b0B.m)@B(s.Cm*e0B.m)); XB=I+up(B(AB.m)@B((I+LB)*(1+1e-12))); XB*=1+1e-12; TT=fa([t for w in ws for t in s.Ta(w,s.pA)]).reshape(M,-1); p1=s.pA+1; X=np.zeros((n,n)); cAr,cKr=cAf.reshape(p1,n,n),s.cAK
        for i in range(0,n,92):
            nr=min(92,n-i); a=mm(TT,cAr[:,i:i+nr].reshape(p1,-1)).reshape(M,nr,n); k=mm(TT,cKr[:,i:i+nr].reshape(p1,-1)).reshape(M,nr,n); L=[]
            for j in range(M):
                ak=k[j]+s.Kb[i:i+nr]; q=ak*b0[j]; t=q[:,::-1].cumsum(1)[:,::-1]*h-q*(h/2); L.append(a[j]-ak*a0[j]+t*e0[j])
            X[i:i+nr]=up(sup(stack(L),0.)).reshape(nr,n)
        o['X']=B((B(X)+B(XB)*f3).hi()); o['alias']=float(f3); o['XB']=float(XB.sum(1).max())
        x=(-ab(s.Sa)+K*(W0.real+dA)).exp(); o['eL']=B(S1(x/(1-x*x).sqrt()).hi()); y=(-2*(s.Sbn+K*(W0.real-dA))).exp(); o['pT']=B(S1(1/(1-y).sqrt()).hi()); o['sg']=B(S1(abs(W0.exp())*(-dA).exp()).lo())
        return o
    def supA(s,Tc,C,r,base):                                                     # upper bound of base + Σ T_k C_k (base is added to the term m=0)
        p=len(Tc)-1; n=s.n; F=C.reshape(p+1,-1); out=np.zeros(n*n)
        for m in range(p+1):
            t=fa([Tc[k][m]*ab(r)**m for k in range(p+1)]).reshape(1,-1); y=mm(t,F)[0]
            if m==0: y=y+Q.v(base).reshape(-1)
            out=(out+y.hi())*(1+4*Q.U)
        return B(out.reshape(n,n))
