"""Check for the left region (from the limit of amplitude 0 to waves of medium size). Formulas; jl.py evaluates them in interval arithmetic.
Line t=ξ/ν, ν=μσ^{-ro}, μ=μ_P(z). θ=H*N, N=sinθ/V-θ/c0, V=σ+(3/ν)∫sinθ, c0=tanμ/μ, H=Σ_k a_k e^{-b_k|ξ|} (k=0: y=μ, k>=1: roots of tan y=c0 y).
Scaled quantities: θ=z³ϑ, N=z⁵N', H=z^{-2}H', V=σ+z²V'. They are bounded up to z=0.
The roots with k<=K1 are integrated in closed form; those with k>K1 are replaced by mass times identity and the remainder is bounded. On the disc centred at the origin K1=0."""
import sys,time,numpy as np
from scal_l import scal,taylor,tn
D=.995; EPS=1e-8; KB=400; U=2.**-53
PI=np.arccos(np.longdouble(-1))
def roots(c0,n):
    c0=np.clongdouble(c0)
    k=np.arange(1,n+1).astype(np.clongdouble); y=(k+.5)*PI-1/((k+.5)*PI)
    for s in np.linspace(0,1,6)[1:]:
        c=1+(c0-1)*s
        for _ in range(8): f=np.sin(y)-c*y*np.cos(y); y=y-f/(np.cos(y)-c*np.cos(y)+c*y*np.sin(y))
    return y
class Reg:
    def __init__(s,f,frac=.35):
        d=np.load(f); s.wc,s.ro,_=d['arg']; s.gr=gr=d['gr']; s.cg,s.cm=d['cg'],d['cm']; s.cA=d['cA'].astype(float); s.h=h=np.diff(gr); n=s.n=len(h); s.X=gr[-1]; s.frac=frac; s.gfix=None
        s.um=2*np.arctanh(np.sqrt(1-np.exp(s.wc))); s.pg,s.pA=len(s.cg)-1,len(s.cA)-1; s.Cm=np.tril(np.ones((n,n)),-1)*h[None,:]+.5*np.diag(h)
        i,j=np.tril_indices(n+1); x=gr[i]-gr[j]; o=np.argsort(x); s.ti,s.tj,s.x=i[o],j[o],x[o]; s.m0=float((s.T(1e-9+0j,s.pg)@s.cm)[0].real)
    def T(s,z,p,dt=complex):
        x=4*np.arctanh(np.atleast_1d(z).astype(np.clongdouble))/np.longdouble(s.um)-1; a=[x*0+1,x]
        for k in range(2,p+1): a.append(2*x*a[-1]-a[-2])
        return np.array(a[:p+1]).T.astype(dt)
    def W(s,c,b):                       # Σ c_k e^{-b_k|g_p-g_q|} (between nodes)
        v=np.zeros(len(s.x),np.result_type(c,b))
        for ck,bk in zip(c,b): m=np.searchsorted(s.x,42/bk.real,'right'); v[:m]+=ck*np.exp(-bk*s.x[:m])
        M=np.zeros((s.n+1,)*2,v.dtype); M[s.ti,s.tj]=v; M[s.tj,s.ti]=v; return M
    def absK(s,c,b):                    # row i, column j: sup_{S∈i} ∫_j Σ c_kβ_k e^{-β_k|S-s|} ds (with the mirror image)
        W=s.W(c,b); n=s.n; q=np.arange(n); hi=W[1:,:-1]-W[1:,1:]; lo=W[:-1,1:]-W[:-1,:-1]; M=np.where(q[:,None]<q[None,:],hi,lo); M[q,q]=2*(-np.expm1(-np.outer(s.h/2,b))@c)
        E=np.exp(-np.outer(s.gr,b)); return M+(E[:-1]*c)@(E[:-1]-E[1:]).T
    def ker(s,z,K):                     # (z²a_k, b_k), k=0..K, and c0, q=z/ν at z
        z=np.clongdouble(z); m=(s.T(z,s.pg,np.clongdouble)@s.cm.astype(np.longdouble))[0]; mu=m*z; c0=np.tan(mu)/mu; y=np.r_[mu,roots(c0,K)] if K else np.array([mu]); q=np.exp(np.longdouble(s.ro)*np.log(1-z*z))/m; a,b=z*(c0**2*y/(1+c0**2*y**2-c0))*q,y*q/z; s.msL=z*z*c0/(c0-1)-2*(a/b).sum(); return a.astype(complex),b.astype(complex),complex(c0),complex(q),complex(m)
    def Kb(s,z,K1):
        a,b,c0,q,m=s.ker(z,K1); h=s.h; w=a/b**2; W=s.W(w,b); M=W[:-1,1:]-W[:-1,:-1]-W[1:,1:]+W[1:,:-1]; M=np.tril(M,-1); M=M+M.T; M[np.arange(s.n)]*=1.
        M[np.arange(s.n),np.arange(s.n)]=2*(w*(np.outer(h,b)+np.expm1(-np.outer(h,b)))).sum(1); E=np.exp(-np.outer(s.gr,b)); dE=E[:-1]-E[1:]; M=(M-(dE*w)@dE.T)/h[:,None]
        ms=complex(s.msL); M[np.arange(s.n),np.arange(s.n)]+=ms; return M,ms,a,b,c0,q
    def disc(s,z0,dl,K1,M=40,ro=None,ro2=None):
        """Disc |z-z0|<=dl (for z0=0 only the points on the circle |z|=dl are needed)"""
        ro=1.3*dl if ro is None else ro; ro2=3.6*dl if ro2 is None else ro2; n,h=s.n,s.h; I=np.eye(n); N=np.arange(M); zs=z0+ro*np.exp(2j*np.pi*(N+.5)/M); ph=np.exp(-1j*np.pi*N/M)
        WD=np.exp(-2j*np.pi*np.outer(N,N)/M)/M*ph[:,None]; pw=ro**N; r3=.8*ro2
        al=(ro/r3)**M/(1-(ro/r3)**M); f3=al*sum((dl/r3)**k for k in range(M))+(dl/r3)**M/(1-dl/r3)
        co_=lambda Y:np.tensordot(WD,np.asarray(Y),1)/pw.reshape((M,)+(1,)*(np.ndim(Y)-1)) if not isinstance(Y,list) else co_(np.asarray(Y))
        sup=lambda Y,B:np.tensordot(dl**N,np.abs(co_(Y)),1)+B*f3
        F={k:[] for k in 'th g sn co V iV a0 b0 r0 dg q mT ms ic V1'.split()}; MA=[];MK=[];MX=[];ka=[];kb=[]
        for z in zs:
            Kb,ms,a,b,c0,q=s.Kb(z,K1); g=(s.T(z,s.pg)@s.cg)[0]; t=Kb@g; th=z**3*t; sn,co=np.sin(th)/z**3,np.cos(th); V1=3*q*(s.Cm@sn); V=1-z*z+z*z*V1; e0=3*q*co
            a0=(co/V-1/c0)/z**2; b0=sn/V**2; A=I+np.tensordot(s.T(z,s.pA)[0],s.cA,1); AK=A@Kb; X=A-I-AK*a0+(AK*b0)@(s.Cm*e0); MA.append(A);MK.append(AK);MX.append(X); ka.append(a);kb.append(b)
            for k,v in dict(th=t,g=g,sn=sn,co=co,V=V,V1=V1,iV=1/V,a0=a0,b0=b0,r0=g-(sn/V-t/c0)/z**2,dg=np.diff(np.r_[-g[0],g,0]),q=q,mT=(1/V[-1]-1/c0)/z**2,ms=ms,ic=1/c0).items(): F[k].append(v)
        # crude bounds used for the aliasing (they hold on the disc of radius r3; for the disc at the origin the circle is enough)
        C=scal(s,z0,r3,K1,roots(complex(s.ker(z0,0)[2]),K1).astype(complex) if K1 else None); assert C['be'].min()>0,'β (crude)'; R=C['rmax']; rl=r3 if z0==0 else abs(z0)-r3; R3=R**3
        gB=abs(C['gT']@s.cg).sum(0)*1.01; KB_=s.absK(C['a']/C['be'],C['be'])+np.diag(np.full(n,C['ms']+2*(C['a']/C['be']).sum())); tB=KB_@gB; snB=np.sinh(R3*tB)/R3; coB=np.cosh(R3*tB); V1B=3*C['q']*(s.Cm@snB); VB=1+R*R*(1+V1B)
        Cv=co_(F['V']); iVl=abs(Cv[0])-np.tensordot(r3**N[1:],abs(Cv[1:]),1); r4=.95*ro2*1.0; o={}
        # lower bound of V (radius r3): the aliasing of the coefficients is bounded by the bound VB for radius r3; beyond order M we have |coefficient of V|<=VB/r3^k, so it is used at radius .9r3
        r5=.75*r3; al5=(ro/r3)**M/(1-(ro/r3)**M); iV5=abs(Cv[0])-np.tensordot(r5**N[1:],abs(Cv[1:]),1)-VB*(al5*sum((r5/r3)**k for k in range(M))+.75**M/.25)-1e-10; o['Vmin']=float(iV5.min()); assert o['Vmin']>0,'lower bound of V'
        f5=(ro/r5)**M/(1-(ro/r5)**M)*sum((dl/r5)**k for k in range(M))+(dl/r5)**M/(1-dl/r5); iVB=1/iV5; rl=r5 if z0==0 else abs(z0)-r5; ic=1/C['cl']
        a0B=(coB*iVB+ic)/rl**2; b0B=snB*iVB**2; e0B=3*C['q']*coB; AB=I+sum(abs(np.tensordot(t,s.cA,1)) for t in C['AT'])*1.01; AKB=AB@KB_; XB=I+AB+AKB*a0B+(AKB*b0B)@(s.Cm*e0B)
        BB=dict(th=tB,g=gB,sn=snB,co=coB,V=VB,V1=V1B,iV=iVB,a0=a0B,b0=b0B,r0=gB+(snB*iVB+tB*ic)/rl**2,dg=np.r_[gB,0]+np.r_[gB[0],gB],q=C['q'],mT=(iVB[-1]+ic)/rl**2,ms=C['ms']+2*(C['a']/C['be']).sum(),ic=ic,A=AB,AK=AKB,X=XB)
        o['f3']=f5; o['XB']=float(XB.sum(1).max())
        def sup(Y,B): Y=np.asarray(Y); return np.tensordot(dl**N,np.abs(co_(Y)),1)+1e-13*np.max(np.abs(Y),0)+B*f5
        EV,em=s.eta(zs,F,MA,ka,kb,K1)
        for k,v in F.items(): o[k]=sup(v,BB[k])+4.5*EV.get(k,1e-13)
        for k,Y in dict(A=MA,AK=MK,X=MX).items(): o[k]=sup(Y,BB[k])+4.5*em
        o['em']=em; big=C
        o['a']=sup(ka,C['a']); Cb=co_(kb); o['bs']=np.tensordot(dl**N,abs(Cb),1)*(1+1e-9)+C['bs']*f5; o['be']=Cb[0].real-np.tensordot(dl**N[1:],abs(Cb[1:]),1)-1e-9*abs(Cb[0])-C['bs']*f5
        o['r']=dl if z0==0 else abs(z0)+dl; r=o['r']
        # the remaining roots (K1<k<=KB, and beyond): upper bounds of |z²a_k| and lower bounds of β_k
        y0=roots(1.+0j,KB+1).real; ks=slice(K1,KB)
        if z0==0:
            Ch=co_(np.array([(s.ker(z,0)[3]-1/s.m0)/z for z in zs])); dm=(dl**N*abs(Ch)).sum()+1e-12+(C['q']+1/s.m0)/r3*f5; dc=tn(dl*C['mB'])*1.0001-1; assert dc<.05    # c0-1 is a series in μ² with positive coefficients
            rho=1/(D*s.m0)-dm; qx=o['q']; be=y0*rho-.35*dc/dl*qx; r_=dl                                                      # |y_k-y_k⁰|<=.35|c0-1|, and |c0-1|/|z| increases with |z|
        else:
            iq=co_(np.array([s.ker(z,0)[3]/z for z in zs])); rho=iq[0].real-(dl**N[1:]*abs(iq[1:])).sum()-1e-12*abs(iq[0])-C['ivu']*f5; Q=(dl**N*abs(iq)).sum()*(1+1e-12)+C['ivu']*f5
            yc=roots(C['c0c'],KB+1).astype(complex); dy=1.35*C['dc']/(C['cl']**2*abs(yc)); assert (dy<.1*abs(yc)).all() and (C['cl']*.9*abs(yc[0]))**2>5.7*(C['cu']+1)      # movement of the roots: same estimate as in scal_l.py
            yr=yc.real-dy; yi=abs(yc.imag)+dy; be=yr*rho-yi*Q; r_=r; y0=yr; qx=o['q']
        c0m=1+dc if z0==0 else C['cu']
        aa=r_*qx*1.02*(1/y0)*(1+c0m/(y0**2)); o['as']=aa[ks]; o['bes']=be[ks]                                                  # |c0²y/(1+c0²y²-c0)| <= 1.02 (1/|y|)(1+|c0-1|/|c0 y|²)
        rem=r_*qx*1.05/(be[KB]/y0[KB])*(1/(np.pi**2*(KB+.5))); o['crem']=rem; o['berem']=be[KB]; o['z0'],o['dl'],o['K1']=z0,dl,K1; return o
    def eta(s,zs,F,MA,ka,kb,K1):
        """Bound for the rounding errors of the samples. The kernel data are computed with 80 bits and rounded. The rounding of the argument of exp enters in the form x e^{-x}."""
        n,h=s.n,s.h; gm=(n+8)*U*1.5; EV={}; em=0.; mx=lambda k,v:EV.__setitem__(k,np.maximum(EV.get(k,0),v))
        for i,z in enumerate(zs):
            a,b=ka[i],kb[i]; w=abs(a/b**2); eK=(4*(len(a)+12)*U*(w*(1+abs(b)/b.real)).sum())/h[:,None]*np.ones((1,n)); Ka=s.absK(abs(a)/b.real,b.real)+np.diag(np.full(n,abs(F['ms'][i]))); r=abs(z)
            T=abs(s.T(z,s.pg))[0]; cf=lambda T:T*(1.5*(len(T)+8)+len(T)*np.arange(len(T))/40)*U; g=abs(F['g'][i]); eg=cf(T)@abs(s.cg); et=Ka@eg+gm*(Ka@g)+eK@g; t=abs(F['th'][i]); sn,co,V,iV=[abs(F[k][i]) for k in ('sn','co','V','iV')]; q=abs(F['q'][i]); ic=abs(F['ic'][i])
            es=(co+r**3*et)*et+12*U*sn; ec=r**6*(sn+et)*et+8*U*co; e1=3*q*(s.Cm@(es+gm*sn))+16*U*3*q*(s.Cm@sn); eV=r*r*e1+8*U*(1+V); ei=eV*iV**2*1.01+4*U*iV
            ea=(ec*iV+co*ei+16*U*(co*iV+ic))/r**2; eb=es*iV**2+2*sn*iV*ei*1.01+8*U*sn*iV**2; er=eg+(es*iV+sn*ei+et*ic+16*U*(sn*iV+t*ic))/r**2; ee=3*q*ec+16*U*3*q*co
            for k,v in dict(th=et,g=eg,sn=es,co=ec,V=eV,V1=e1,iV=ei,a0=ea,b0=eb,r0=er,dg=np.r_[eg,0]+np.r_[eg[0],eg]+4*U*np.r_[g,0],mT=float(ea[-1]),q=16*U*q,ic=16*U,ms=float(64*U*abs(F['ms'][i])+1e-15)).items(): mx(k,v)
            TA=abs(s.T(z,s.pA))[0]; eA=np.tensordot(cf(TA),abs(s.cA),1); A=abs(MA[i]); AK=A@Ka; eAK=eA@Ka+gm*AK+A@eK; a0,b0,e0=abs(F['a0'][i]),abs(F['b0'][i]),3*q*co; M2=(AK*b0)@s.Cm
            eX=eA+eAK*a0+AK*ea+((eAK*b0+AK*eb)@s.Cm+gm*M2)*e0+M2*ee+4*U*(A+AK*a0+M2*e0); em=max(em,eA.max(),eAK.max(),eX.max())
        return EV,float(em)
    def setup(s,o):
        assert o['be'].min()>0 and o['bes'].min()>0,'β'
        h,n,gr,X=s.h,s.n,s.gr,s.X; r=o['r']; r2,r3,r4=r*r,r**3,r**4; ch,sh=np.cosh,np.sinh; cum=lambda x:np.cumsum(h*x); pre=lambda x:np.cumsum(h*x)-h*x; Q3=3*o['q']
        be,bs=o['be'],o['bs']; cl=o['a']/be; cs=np.r_[o['as']/o['bes'],o['crem']]; bes=np.r_[o['bes'],o['berem']]; g=s.gfix or s.frac*be[0]
        Ka=s.absK(cl,be); Kb1=s.absK(cl*bs,be); O=np.minimum(Kb1*h[:,None]/2,2*Ka); R=np.minimum(Kb1.T*h[None,:]**2/3/h[:,None],2*Ka.T*h[None,:]/h[:,None]); Ts=s.absK(cs,bes)+np.diag(np.full(n,o['ms']+2*o['crem'])); O=O+Ts; R=R+Ts
        def nodecell(c,b):                                                                          # from node p to cell i: ∫_i Σcβe^{-β|ξ-p|}, sup_i Σ c e^{-β|ξ-p|} (with the mirror node)
            W=s.W(c,b); E=np.exp(-np.outer(gr,b)); S=(E*c)@E.T; return abs(W[:,1:]-W[:,:-1])+S[:,:-1]-S[:,1:],np.maximum(W[:,1:],W[:,:-1])+S[:,:-1]
        jp=o['dg'].copy(); jp[0]/=2; I1,_=nodecell(cl,be); _,S0=nodecell(cs,bes); I2,_=nodecell(cs/bes,bes); eps=jp@S0; eta=np.minimum(jp@I2/h,eps); dth=jp@I1+eps
        allc,allb=np.r_[cl,cs],np.r_[be,bes]; aa=allc*allb; eX=np.exp(-np.outer(X-gr,allb)); eM=np.exp(-np.outer(X+gr,allb)); colT=(eX[1:]+eM[1:])@(aa/(allb+g)); rowT=((eX[1:]-eX[:-1])+(eM[:-1]-eM[1:]))@allc; tm=(aa*(1/(allb-g)+2/(allb+g))).sum(); assert (allb>g).all()
        sn,co,iVi=o['sn'],o['co'],o['iV']; asn=sn*ch(r3*dth)+co*sh(r3*dth)/r3; aco=co*ch(r3*dth)+r3*sn*sh(r3*dth); ds=co*sh(r3*dth)/r3+sn*(ch(r3*dth)-1)
        tT=o['g']@rowT; eV1=asn*r3*r3*dth**2/2+co*eta; ec=Q3*(pre(eV1)+h*eV1/2); dv=Q3*h/2*asn+ec; eV=Q3*h/4*2*ds+ec; lV=1/iVi-r2*dv; assert lV.min()>0,'lV'; iV=1/lV
        dw=dv*iVi*iV; ew=(eV+r2*dv**2*iV)*iVi**2                                                    # |1/V̂-1/V_i|/z² and its average
        a0,b0,r0=o['a0'],o['b0'],o['r0']
        er=r4*asn*dth**2/2*iVi+a0*eta+sn*ew+ds*dw+r0; sr=a0*dth+r4*(asn*dth**2/2)*iVi+(sn+ds)*dw+r0
        vA=lV[-1]-r2*Q3*sh(r3*tT)/r3/g-r2*Q3*h[-1]*asn[-1]; assert vA>0; vT=1/vA; dT=dv[-1]+Q3*h[-1]*asn[-1]+Q3*sh(r3*tT)/r3/g; mT=o['mT']+dT*iVi[-1]*vT; cT=ch(r3*tT)
        gT=mT*tT+r4*tT**3/6*cT*vT
        da=r4*asn*dth*iV+co*dw; ma=a0+da; db=ds*iV**2+sn*dw*r2*(iV+iVi); mb=asn*iV**2; me=Q3*aco; de=Q3*asn*r3*dth*r3; A,AK,Xm=o['A'],o['AK'],o['X']
        def push(avg,sup,T): t=colT*T; return O@sup+AK@avg+A@(R@sup+t)+t,sup@rowT+T*tm
        Y=push(er,sr,gT)
        def G(u):
            uc,uT=u; E=cum(me*uc); s2=asn*r3*ch(r3*uc)+aco*sh(r3*uc); E2=cum(Q3*s2*r3*uc**2/2); DD=E+E2                          # deviation of V, divided by z²
            if (lV<=r2*DD).any(): return None
            k=1/(lV-r2*DD); Ds=aco*sh(r3*uc)/r3+asn*(ch(r3*uc)-1); q=s2*r*uc**2/2*iV+asn*E2*iV**2+r2*asn*DD**2*iV**2*k+Ds*DD*iV*k
            avg=da*uc+db*E+b0*(pre(de*uc)+h*de*uc/2+h*me*uc/4)+q; sp=ma*uc+mb*E+q
            s2T=sh(r3*tT)*ch(r3*uT)+cT*sh(r3*uT); ET=E[-1]+Q3*cT*uT/g; E2T=E2[-1]+Q3*s2T*r3*uT**2/(4*g); DT=ET+E2T; kT=vA-r2*DT
            if kT<=0: return None
            kT=1/kT; snT=sh(r3*tT)/r3; DsT=cT*sh(r3*uT)/r3+snT*(ch(r3*uT)-1); T=(mT+r4*tT**2/2*cT*vT)*uT+snT*vT**2*ET+s2T*r*uT**2/2*vT+snT*E2T*vT**2+r2*snT*DT**2*vT**2*kT+DsT*DT*vT*kT
            y=push(avg,sp,T); return Y[0]+y[0]+Xm@uc,Y[1]+y[1]
        s.dbg=dict(Y=float(Y[0].max()),th=float(o['th'].max()),dth=float(dth.max()),X=float(Xm.sum(1).max()),r0=float(r0.max()),f3=o['f3'],Ts=float(Ts.sum(1).max()),O=float(O.sum(1).max()),g=float(g)); return Y,G
    def solve(s,G,Y,it=300):
        u=Y
        for _ in range(it):
            v=G(u)
            if v is None or v[0].max()>3: return None
            d=max(abs(v[0]-u[0]).max(),abs(v[1]-u[1])); u=v
            if d<1e-7: break
        return u
