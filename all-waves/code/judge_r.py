"""Check for the right region (which contains the maximum of F): for each boundary disc |w-w_j|<=δ, a common ball |θ-θ_P|<=U is mapped into itself. Formulas; jr.py evaluates them in interval arithmetic.
θ=K*N, N=cP sinθ/V, V=σ+3c∫P sinθ dS, P=e/sqrt(1+e²), e=exp(S+κw), σ=e^w, c=2/π, K(r)=(1/π)ln coth(|r|/2).
Quantities analytic in z are expanded into Taylor coefficients by a discrete Fourier transform with M points on the circle of radius ϱ; the aliasing is bounded by crude bounds at the radius ϱ₂.
Rounding in this double precision version: the errors of the steps are about 1e-12 and are covered by the final margin EPS=1e-8 (estimated separately)."""
import sys,time,json,numpy as np
c=2/np.pi; EPS=1e-8; U=2.**-53; ETM=3e-10      # allowance for rounding in the matrix entries. eta() checks for each disc that it is sufficient. For vectors the values of eta() are added entry by entry
_k=np.arange(1,200001,2.)
from j12 import J1,J2             # Arb
def tables(h,n,M=240):
    m=np.arange(n+1)*h; j2=J2(m); kb=np.r_[2*j2[1],j2[2:]+j2[:-2]-2*j2[1:-1]]/h; j1=J1(m); R=np.zeros(n);O=np.zeros(n); q=h/M; near=40
    x=J1(np.arange((near+2)*M+1)*q); J=lambda p:np.sign(p)*x[np.abs(p)]; sh=4*J1(q/4)[0]
    for d in range(near):
        s=np.arange(d*M,(d+1)*M+1); ki=(J(s)-J(s-M))/h; lo,hi=np.minimum(ki[1:],ki[:-1]),np.maximum(ki[1:],ki[:-1])
        if d==0: hi=np.maximum(hi,2*J1(h/2)[0]/h)                       # k_i(s) is unimodal with maximum at the midpoint
        mu=kb[d]/h; R[d]=np.maximum(abs(hi-mu),abs(lo-mu)).sum()*q; b=0; mid,wd=(hi+lo)/2,(hi-lo).sum()*q/2
        for a in range(0,M+1,4): b=max(b,abs((J(s[1:]-a)-J(s[:-1]-a))-mid*q).sum()+ (0 if d else 2*q*0))
        # oscillation of K(S-s) in the subcell of s: monotone, so the difference of the end values; the movement of S (4q) contributes the total variation 4J1(2q)
        r=np.arange(d*M-M,(d+1)*M+1); 
        Kv=lambda p:np.log(1/np.tanh(np.maximum(np.abs(p),1e-300)*q/2))/np.pi
        if d>=2: osc=(Kv((d-1)*M)-Kv(d*M+M))*q                          # difference of the end values times the width of the subcell
        elif d==1: osc=2*J1(q)[0]+(Kv(1)-Kv(2*M))*q
        else: osc=4*J1(q)[0]+2*(Kv(1)-Kv(M))*q
        O[d]=b+wd+osc+4*J1(2*q)[0]
        if d>=2:                                                        # far away the mean value theorem can be better
            kp=1/np.pi/np.sinh((d-1)*h); O[d]=min(O[d],h*h*kp); R[d]=min(R[d],h*h*kp/2)
    for d in range(near,n): kp=1/np.pi/np.sinh((d-1)*h); R[d]=h*h*kp/2; O[d]=h*h*kp
    return kb,R,O,j1
def toe(v): i=np.arange(len(v)); return v[np.abs(i[:,None]-i[None,:])]
class Reg:
    def __init__(s,f,g=.2):
        d=np.load(f); s.cg,s.c0,s.c1=d['cg'],float(d['c0']),float(d['c1']); s.wc,s.h,s.Sa,s.Sb,_,s.kap=d['arg']; h=s.h; s.g=g; n=s.n=int(round((s.Sa+s.Sb)/h)); s.nod=-s.Sa+h*np.arange(n+1)
        s.cA=d['cA'].astype(float); kb,R,O,j1=tables(h,n); s.Kb,s.R,s.O=toe(kb),toe(R),toe(O); s.Ke=np.diff(j1)                 # Ke[d]=∫ K over the d-th cell from the edge
        s.colT=np.pi/4-j1[:n][::-1]; s.colL=np.pi/4-j1[:n]; s.tm=np.tan(np.pi*g/2)/g; s.Cm=h*(np.tril(np.ones((n,n)),-1)+.5*np.eye(n))
        i=np.arange(n+1); D=np.abs(i[:,None]-np.arange(n)[None,:]-.5).astype(int); s.Kn=s.Ke[np.minimum(D,n-1)]                            # ∫K from node j over cell i
        s.pg,s.pA=len(s.cg)-1,len(s.cA)-1
    def T(s,w,p):                                                                            # the recurrence is run with 80 bits and rounded to double precision
        x=(np.atleast_1d(w).astype(np.clongdouble)-np.longdouble(s.c0))/np.longdouble(s.c1); a=[x*0+1,x]
        for k in range(2,p+1): a.append(2*x*a[-1]-a[-2])
        return np.array(a[:p+1]).T.astype(complex)
    def Tc(s,w0,p):                                                                          # coefficients of ζ in T_k((w0+ζ-c0)/c1)
        x0=(w0-s.c0)/s.c1; a=[np.array([1.+0j]),np.array([x0,1./s.c1])]
        for k in range(2,p+1): q=np.zeros(k+1,complex); q[:k]+=2*x0*a[-1]; q[1:]+=2/s.c1*a[-1]; q[:k-1]-=a[-2]; a.append(q)
        M=np.zeros((p+1,p+1),complex)
        for k,q in enumerate(a[:p+1]): M[k,:len(q)]=q
        return M
    def cellP(s,w): e=np.exp(s.nod+s.kap*w); return np.diff(np.arcsinh(e))/s.h
    def disc(s,w0,dl,M=16,ro=None,ro2=None):
        """The set of upper bounds on the disc |w-w0|<=dl"""
        ro=1.5*dl if ro is None else ro; ro2=3*dl if ro2 is None else ro2; n,h=s.n,s.h; I=np.eye(n); K=s.kap; ws=w0+ro*np.exp(2j*np.pi*np.arange(M)/M)
        # P and its slope: S in a cell of width h, w in the disc. The ratio of e to its central value is e^{τ}, |τ|<=t
        ec=np.exp((s.nod[1:]+s.nod[:-1])/2+K*w0)
        def Pb(r,cell): 
            t=K*r+cell*h/2; a=abs(ec); lo=abs(1+ec*ec)-a*a*(np.exp(2*t)-1); assert lo.min()>0,'1+e² is close to 0'; up=a*np.exp(t); return up/np.sqrt(lo),up/lo**1.5
        p_,dpS=Pb(dl,1); P2=Pb(ro2,1)[0]; dP=dpS*h/2
        # crude bounds (radius ro2)
        gc=s.Tc(w0,s.pg).T@s.cg; rp=ro2**np.arange(s.pg+1); gB=rp@abs(gc); tB=rp@abs(gc@s.Kb); snB,coB=np.sinh(tB),np.cosh(tB); al=(ro/ro2)**M/(1-(ro/ro2)**M); tl=(dl/ro2)**M/(1-dl/ro2)
        AB=I+sum(ro2**m*abs(np.tensordot(t,s.cA,1)) for m,t in enumerate(s.Tc(w0,s.pA).T))
        F=dict(P=[],th=[],g=[],sn=[],co=[],V=[],r0=[],iV=[],dg=[]); MA=[];MK=[];MX=[]; keep=[]
        for w in ws:
            P=s.cellP(w); g=(s.T(w,s.pg)@s.cg)[0]; th=s.Kb@g; sn,co=np.sin(th),np.cos(th); V=np.exp(w)+3*c*(s.Cm@(P*sn)); keep.append((w,P,sn,co,V))
            for k,v in dict(P=P,th=th,g=g,sn=sn,co=co,V=V,iV=1/V,r0=g-c*P*sn/V,dg=np.diff(np.r_[0,g,0])).items(): F[k].append(v)
        W=np.exp(-2j*np.pi*np.outer(np.arange(M),np.arange(M))/M)/M
        def co_(Y): Y=np.asarray(Y); return np.tensordot(W,Y,1)/ (ro**np.arange(M)).reshape((M,)+(1,)*(Y.ndim-1))
        def sup(Y,B,r=dl): C=np.abs(co_(Y)); return np.tensordot(r**np.arange(M),C,1)+(ETM if np.ndim(Y)==3 else 0)+1e-13*np.max(np.abs(Y),0)+B*(al*sum((r/ro2)**k for k in range(M))+tl)
        VB=abs(np.exp(w0))*np.exp(ro2)+3*c*(s.Cm@(P2*snB)); Cv=co_(F['V']); 
        def infV(r): C=abs(Cv); return C[0]-np.tensordot(r**np.arange(1,M),C[1:],1)-VB*(al*sum((r/ro2)**k for k in range(M))+(r/ro2)**M/(1-min(r/ro2,.999)) if r<ro2 else 0)
        # lower bound of V at radius ro2, as a function of w: |V''..| is used, with the slightly smaller radius .8ro2 as crude radius
        r3=.8*ro2; iv3=infV(r3)*(1-1e-9)-1e-11; assert iv3.min()>0,'lower bound of V is negative'
        al3=(ro/r3)**M/(1-(ro/r3)**M); tl3=(dl/r3)**M/(1-dl/r3); f3=al3*sum((dl/r3)**k for k in range(M))+tl3
        sup3=lambda Y,B:np.tensordot(dl**np.arange(M),np.abs(co_(Y)),1)+(ETM if np.ndim(Y)==3 else 0)+1e-13*np.max(np.abs(Y),0)+B*f3
        o={}; a0B=c*P2*coB/iv3; b0B=c*P2*snB/iv3**2; e0B=3*c*P2*coB
        LB=s.Kb*a0B+(s.Kb*b0B)@(s.Cm*e0B); XB=I+AB@(I+LB); KB=AB@s.Kb
        for w,P,sn,co,V in keep:
            A=I+np.tensordot(s.T(w,s.pA)[0],s.cA,1); AK=A@s.Kb; X=A-I-(AK*(c*P*co/V))+ (AK*(c*P*sn/V**2))@(s.Cm*(3*c*P*co)); MA.append(A);MK.append(AK);MX.append(X)
        EV,em=s.eta(ws,keep,F,MA); o['em']=em; EV={k_:3.5*v_ for k_,v_ in EV.items()}; assert em*5<ETM,'rounding %.1e'%em      # Σ(dl/ro)^k<3
        o['P']=EV['P']+sup(F['P'],P2); o['p']=p_; o['dP']=dP; o['th']=EV['th']+sup(F['th'],tB); o['g']=EV['g']+sup(F['g'],gB); gb=np.r_[0,gB]+np.r_[gB,0]; o['jump']=EV['dg']+sup(F['dg'],gb)
        o['sn']=EV['sn']+sup(F['sn'],snB); o['co']=EV['co']+sup(F['co'],coB); o['iVi']=EV['iV']+sup3(F['iV'],1/iv3); o['Vi']=1/o['iVi']; o['r0']=EV['r0']+sup3(F['r0'],gB+c*P2*snB/iv3)
        a0B=c*P2*coB/iv3; b0B=c*P2*snB/iv3**2; e0B=3*c*P2*coB; o['b0']=EV['b0']+sup3([c*P*sn/V**2 for w,P,sn,co,V in keep],b0B); o['V0']=Cv[0]
        o['A']=sup3(MA,AB); o['AK']=sup3(MK,KB); o['X']=sup3(MX,XB); o['alias']=f3; o['XB']=float(XB.sum(1).max()); o['w0'],o['dl']=w0,dl
        eL=np.exp(-s.Sa+K*(w0.real+dl)); o['eL']=eL/np.sqrt(1-eL*eL); eR=np.exp(-2*(s.Sb+K*(w0.real-dl))); o['pT']=1/np.sqrt(1-eR); o['sg']=abs(np.exp(w0))*np.exp(-dl)
        return o
    def eta(s,ws,keep,F,MA):
        """Bound for the rounding errors of the samples (maximum over the entries). Error of an inner product of length n <= (n+8)U Σ|a||b|, elementary functions relative 8U, kernel table entries 1e-15·(size of J2)/h.
        Returns (vectors, matrices). The factor up to 3 from the Fourier transform and the sum over dl/ro is taken into account by the caller."""
        n,h=s.n,s.h; gm=(n+8)*U*1.5; eK=6*U*np.pi/4*(s.Sa+s.Sb)/h; EV={}; em=0.
        for q in range(len(ws)):
            w,P,sn,co,V=keep[q]; g=abs(F['g'][q]); T=abs(s.T(w,s.pg))[0]; cf=lambda T:T*(1.5*(len(T)+8)+len(T)*np.arange(len(T))/40)*U; eg=cf(T)@abs(s.cg)
            eP=64*U*(1/h+abs(P)); eth=s.Kb@eg+gm*(s.Kb@g)+eK*g.sum(); sc=abs(co)+eth; es=sc*eth+8*U*abs(sn); f=abs(P)*es+eP*abs(sn); eV=3*c*(s.Cm@f+gm*(s.Cm@abs(P*sn)))+8*U*abs(V); iV=abs(1/V)
            ei=eV*iV**2*1.01; e0=c*(eP*abs(co)*iV+abs(P)*(abs(sn)+eth)*eth*iV+abs(P*co)*ei)+8*U*c*abs(P*co)*iV; eb=c*(f*iV**2+2*abs(P*sn)*iV*ei)*1.01+8*U*c*abs(P*sn)*iV**2; er=eg+c*(f*iV+abs(P*sn)*ei); ee=3*c*(eP*abs(co)+abs(P)*(abs(sn)+eth)*eth)
            [EV.__setitem__(k_,np.maximum(EV.get(k_,0),v_)) for k_,v_ in dict(P=eP,th=eth,g=eg,sn=es,co=(abs(sn)+eth)*eth+8*U*abs(co),V=eV,iV=ei,r0=er,b0=eb,dg=np.r_[eg,0]+np.r_[0,eg]).items()]
            TA=abs(s.T(w,s.pA))[0]; eA=np.tensordot(cf(TA),abs(s.cA),1); A=abs(MA[q]); r=A.sum(1).max(); AK=A@s.Kb; eAK=eA@s.Kb+gm*AK+eK*r
            a0=c*abs(P*co)*iV; b0=c*abs(P*sn)*iV**2; e_=3*c*abs(P*co); M2=(AK*b0)@s.Cm; eX=eA+eAK*a0+AK*e0+((eAK*b0+AK*eb)@s.Cm+gm*M2)*e_+M2*ee+4*U*(A+AK*a0+M2*e_); em=max(em,eA.max(),eAK.max(),eX.max())
        return EV,float(em)
    def setup(s,o):
        """The inequality G(u) for each disc. u=(cells, coefficient of the right tail, left tail)"""
        h,g=s.h,s.g; cum=lambda x:h*np.cumsum(x); pre=lambda x:h*(np.cumsum(x)-x); ch,shh=np.cosh,np.sinh
        P,p,dP,ssn,sco,iVi=o['P'],o['p'],o['dP'],o['sn'],o['co'],o['iVi']; dth=o['jump']@s.Kn; asn=ssn*ch(dth)+sco*shh(dth); aco=sco*ch(dth)+ssn*shh(dth); ds=shh(dth)*sco+ssn*(ch(dth)-1)
        tL=(o['g']*s.Ke).sum(); tT=(o['g'][::-1]*s.Ke).sum(); eL=o['eL']; pT=o['pT']
        psup=p*asn; ePs=dP*ds+P*(asn*dth**2/2); os=dP*asn+P*ds; evL=3*c*eL*shh(tL)
        ec=3*c*(pre(ePs)+h*ePs/2)+evL; dv=3*c*h/2*psup+ec; eV=3*c*h/4*2*os+ec; lV=1/iVi-dv; assert lV.min()>0; iV=1/lV
        dw=dv*iVi*iV; ew=(eV+dv**2*iV)*iVi**2; r0=o['r0']
        er=c*(P*asn*dth**2/2*iVi+P*ssn*ew+dP*ds*iVi+dP*dw*ssn+P*ds*dw+dP*ds*dw)+r0
        sr=c*(dP*ssn*iVi+P*ds*iVi+P*ssn*dw+dP*ds*iVi+dP*ssn*dw+P*ds*dw+dP*ds*dw)+r0
        VT=lV[-1]-3*c*h*psup[-1]-3*c*pT*shh(tT); assert VT>0; vT=1/VT; vL=1/(o['sg']-evL)
        gT=c*pT*shh(tT)*vT; gL=c*eL*shh(tL)*vL
        ma=c*p*aco*iV; mb=c*p*asn*iV**2; me=3*c*p*aco; da=c*((dP*aco+P*asn*dth)*iV+P*sco*dw); db=c*((dP*asn+P*ds)*iV**2+P*ssn*dw*(iV+iVi)); de=3*c*(dP*aco+P*asn*dth); b0=o['b0']
        A,AK,X=o['A'],o['AK'],o['X']; colT,colL,Ke=s.colT,s.colL,s.Ke
        def push(avg,sup,T,L):
            t=colT*T+colL*L; return s.O@sup+AK@avg+A@(s.R@sup+t)+t,(sup[::-1]*Ke).sum()+T*s.tm+L*colL[-1],(sup*Ke).sum()+2*L*np.pi/4+T*colT[0]
        Y=push(er,sr,gT,gL)
        def G(u):
            uc,uT,uL=u; Lq=3*c*eL; E0=Lq*ch(tL)*uL; E=cum(me*uc)+E0                                   # upper bound of E
            s2=asn*ch(uc)+aco*shh(uc); E2=cum(3*c*p*s2*uc**2/2)+Lq*(shh(tL)*ch(uL)+ch(tL)*shh(uL))*uL**2/2; D=E+E2
            if (lV<=D).any(): return None
            k=1/(lV-D); Ds=aco*shh(uc)+asn*(ch(uc)-1); q=c*p*(s2*uc**2/2*iV+asn*E2*iV**2+asn*D**2*iV**2*k+Ds*D*iV*k)
            avg=da*uc+db*E+b0*(pre(de*uc)+h*de*uc/2+h*me*uc/4+E0)+q; sp=ma*uc+mb*E+q
            sT=shh(tT)*ch(uT)+ch(tT)*shh(uT); ET=E[-1]+3*c*pT*ch(tT)*uT/g; E2T=E2[-1]+3*c*pT*sT*uT**2/(4*g); DT=ET+E2T
            if VT<=DT: return None
            kT=1/(VT-DT); DsT=sT; T=c*pT*(ch(tT)*vT*uT+shh(tT)*vT**2*ET+sT*uT**2/2*vT+shh(tT)*E2T*vT**2+shh(tT)*DT**2*vT**2*kT+(ch(tT)*shh(uT)+shh(tT)*(ch(uT)-1))*DT*vT*kT)
            sL=shh(tL)*ch(uL)+ch(tL)*shh(uL); DL=D[0]; kL=1/(1/vL-DL); 
            if kL<=0: return None
            L=c*eL*(ch(tL)*vL*uL+shh(tL)*vL**2*DL+sL*uL**2/2*vL+shh(tL)*DL**2*vL**2*kL+(ch(tL)*shh(uL)+shh(tL)*(ch(uL)-1))*DL*vL*kL)
            y=push(avg,sp,T,L); return Y[0]+y[0]+X@uc,Y[1]+y[1],Y[2]+y[2]
        s.dbg=dict(Y=float(Y[0].max()),dth=float(dth.max()),tT=float(tT),X=float(X.sum(1).max()),alias=o['alias'],XB=o['XB']); return Y,G
    def solve(s,G,Y,it=200,fac=1.):
        u=Y
        for _ in range(it):
            v=G(u)
            if v is None or v[0].max()>1: return None
            d=max(abs(v[0]-u[0]).max(),abs(v[1]-u[1]),abs(v[2]-u[2])); u=v
            if d<1e-7: break
        return u
