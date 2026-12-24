"""Check for the left region (judge_l.py) in interval arithmetic. The formulas of setup and G are taken directly from the source of judge_l.py; only np and the computation of the kernel are replaced.
The kernel is a sum of exponentials, so the entries between cells are summed in the factored form w_k e^{-b_k gap}(1-e^{-b_k h_i})(1-e^{-b_k h_j}), which avoids cancellation."""
import sys,time,inspect,textwrap,numpy as np
import ball as Q
from ball import B,arb,acb,fa,ta,mm,up,cat,stack
from jr import NP,shim,ab
import judge_l as J
D='0.995'; PIa=arb.pi(); I0=acb(0); one=arb(1); REL=4*Q.U
S1=lambda f:fa([f])[0]; hiS=lambda f:B(S1(f).hi()); loS=lambda f:B(S1(f).lo())
def solve_roots(c,n):
    """Enclosures of the roots y_1..y_n of tan y = c y (existence and uniqueness by the interval Newton method)"""
    c=acb(c); cm=complex(c); y=J.roots(cm,n); out=[]
    for k in range(n):
        t=acb(float(y[k].real),float(y[k].imag)); cmid=acb(c.real.mid(),c.imag.mid()); f=lambda t,c:t.sin()-c*t*t.cos(); fp=lambda t,c:(1-c)*t.cos()+c*t*t.sin()
        for _ in range(3): t=t-f(t,cmid)/fp(t,cmid); t=acb(t.real.mid(),t.imag.mid())
        rad=8*float(abs(f(t,c)/fp(t,c)).upper())+1e-25; Y=acb(arb(t.real,rad),arb(t.imag,rad)); N=t-f(t,c)/fp(Y,c); assert abs(N.real-t.real)<rad and abs(N.imag-t.imag)<rad; assert PIa*(k+1)<N.real and N.real<PIa*(k+2),'strip'
        out.append(N)
    return out
class _R:
    def __getitem__(s,k): return cat(k if isinstance(k,tuple) else (k,))
def shimL():
    n=shim(); n.r_=_R(); n.outer=lambda a,b:Q.v(a).reshape(-1,1)*Q.v(b).reshape(1,-1); return n
class Reg:
    def __init__(s,f,frac=.35):
        d=np.load(f); s.wc,s.ro=float(d['arg'][0]),float(d['arg'][1]); gr=d['gr'].astype(float); s.cg=d['cg'].astype(float); s.cm=d['cm'].astype(float).ravel(); s.cA=d['cA'].astype(float); n=s.n=len(gr)-1; s.ga=[ab(x) for x in gr]; s.h=fa([b-a for a,b in zip(s.ga,s.ga[1:])]); s.gr=B(gr); s.X=s.gr[-1]; s.frac=frac; s.gfix=.07
        s.um=ab(2*np.arctanh(np.sqrt(1-np.exp(s.wc)))); s.pg,s.pA=len(s.cg)-1,len(s.cA)-1; s.m0=sum((ab(c)*(-1)**k for k,c in enumerate(s.cm)),arb(0)); s.cAr=B(s.cA.reshape(s.pA+1,-1)); s._c={}
        src=textwrap.dedent(inspect.getsource(J.Reg.setup)); i=src.index('    def nodecell'); j=src.index("    jp=o['dg'].copy()"); src=src[:i]+'    nodecell=s.nodecell\n'+src[j:]; src=src.replace("jp=o['dg'].copy(); jp[0]/=2","jp=np.r_[o['dg'][0]/2,o['dg'][1:]]"); assert 'jp=np.r_' in src
        ns=dict(np=shimL(),PI=None); exec(src,ns); s._setup=ns['setup']
    def setup(s,o): return s._setup(s,o)
    def Tz(s,z,p): x=4*z.atanh()/s.um-1; a=[acb(1),x]; [a.append(2*x*a[-1]-a[-2]) for k in range(2,p+1)]; return a[:p+1]
    # ---- sums of exponentials
    def fac(s,b):                                                               # b: list of acb/arb -> φ=1-e^{-bh} (n,K), E=e^{-b g_p} (n+1,K), f=e^{-bh}
        ph=[];f=[];E=[]
        ha=[y-x for x,y in zip(s.ga,s.ga[1:])]
        for x in ha:
            for t in b: u=(-t*x).expm1(); ph.append(-u); f.append(u+1)
        for g in s.ga: E+=[(-t*g).exp() for t in b]
        K=len(b); return fa(ph).reshape(s.n,K),fa(f).reshape(s.n,K),fa(E).reshape(s.n+1,K)
    def facr(s,b):                                                              # real case (upper bounds). Values for the same b are stored
        b=np.asarray(b,float); k=b.tobytes()
        if k not in s._c:
            if len(s._c)>5: s._c.clear()
            p,f,E=s.fac([ab(x) for x in b]); s._c[k]=(p.hi(),f.hi(),E.hi(),b)
        return s._c[k]
    def node(s,c,b,phi):                                                        # D[p,j]=Σ c e^{-β dist(node p, cell j)}·(φ_j)
        ph,f,E,_=s.facr(b); n=s.n; K=len(c); w=(ph if phi else np.ones_like(ph))*c; O=np.zeros((n+1,n)); S=w.copy()
        for p in range(1,n+1):                                                  # j<p: column j times e^{-β(g_p-g_{j+1})}
            if p>1: S[:p-1]*=f[p-1]
            O[p,:p]=S[:p].sum(1)
        S=w.copy()
        for p in range(n-1,-1,-1):                                              # j>=p: e^{-β(g_j-g_p)}
            if p<n-1: S[p+1:]*=f[p]
            O[p,p:]=S[p:].sum(1)
        return O*(1+(4*n+4*K+40)*Q.U)+Q.TINY
    def absK(s,c,b):
        c,b=up(c),(b.lo() if isinstance(b,B) else np.asarray(b,float)); assert (b>0).all(); n=s.n; O=s.node(c,b,True); q=np.arange(n); M=np.where(q[:,None]<q[None,:],O[1:],O[:-1]); ph,f,E,_=s.facr(b)
        M[q,q]=2*up(-Q.expm1(-(s.h/2).reshape(-1,1)*B(b).reshape(1,-1))@B(c)); im=B(E[:-1]*c*(1+4*Q.U))@B((E[:-1]*ph).T*(1+4*Q.U)); return B((B(M)+im).hi())
    def nodecell(s,c,b):
        c,b=up(c),b.lo(); O1=s.node(c,b,True); O0=s.node(c,b,False); ph,f,E,_=s.facr(b); Ec=B(E*c*(1+4*Q.U)); return B((B(O1)+Ec@B((E[:-1]*ph).T*(1+4*Q.U))).hi()),B((B(O0)+Ec@B(E[:-1].T)).hi())
    def ker(s,z,K1):
        T=s.Tz(z,s.pg); m=sum((t*ab(c) for t,c in zip(T,s.cm)),I0); mu=m*z; c0=mu.tan()/mu; y=[mu]+(solve_roots(c0,K1) if K1 else []); q=(ab(s.ro)*(1-z*z).log()).exp()/m; a=[z*(c0*c0*t/(1+c0*c0*t*t-c0))*q for t in y]; b=[t*q/z for t in y]; ms=z*z*c0/(c0-1)-2*sum((p/r for p,r in zip(a,b)),I0); return a,b,c0,q,m,ms,T
    def Kbm(s,z,K1):
        a,b,c0,q,m,ms,T=s.ker(z,K1); n=s.n; K=len(a); w=[x/(t*t) for x,t in zip(a,b)]; ph,f,E=s.fac(b); wB=fa(w)
        for x in (ph,f,wB): assert (x.r<=REL*np.abs(x.m)+1e-280).all(),'relative error'
        # relative error of S <= n·(4+6)U, products and sums add (K+20)·6U
        rel=(12*(n+5)+8*(K+30))*Q.U; M=np.zeros((n,n),complex); R=np.zeros((n,n)); S=np.array(ph.m); wp=ph.m*wB.m; aS=np.abs(ph.m); awp=np.abs(wp); af=np.abs(f.m)
        for i in range(1,n):
            if i>1: S[:i-1]*=f.m[i-1]; aS[:i-1]*=af[i-1]
            M[i,:i]=S[:i]@wp[i]; R[i,:i]=aS[:i]@awp[i]
        R=R*rel*1.01+(R>=0)*1e-280; i,j=np.triu_indices(n,1); M[i,j]=M[j,i]; R[i,j]=R[j,i]
        dg=[2*sum((x*(t*h+(-t*h).expm1()) for x,t in zip(w,b)),I0) for h in [y-x for x,y in zip(s.ga,s.ga[1:])]]; g=fa(dg); q_=np.arange(n); M[q_,q_]=g.m; R[q_,q_]=g.r
        dE=E[:-1]*ph; G=(B(M,R)-(dE*wB.reshape(1,-1))@dE.T)/s.h.reshape(-1,1); m_,r_=G.m.copy(),np.array(G.r); t=B(m_[q_,q_],r_[q_,q_])+S1(ms); m_[q_,q_]=t.m; r_[q_,q_]=t.r; G=B(m_,r_)
        return G,ms,a,b,c0,q,T
    def tay(s,p,x0,rho):                                                         # [m][k]: coefficient of δ^m in T_k(x0+δ), times rho^m
        a=[[acb(1)],[x0,acb(1)]]
        for k in range(2,p+1):
            q=[I0]*(k+1)
            for i,t in enumerate(a[-1]): q[i]=q[i]+2*x0*t; q[i+1]=q[i+1]+2*t
            for i,t in enumerate(a[-2]): q[i]=q[i]-t
            a.append(q)
        return [[(a[k][m]*rho**m if m<len(a[k]) else I0) for k in range(p+1)] for m in range(p+1)]
    def scal(s,z0,r,K1):                                                         # the same formula as scal_l.scal, in Arb (the 1% margin S is not needed)
        Z=acb(z0.real,z0.imag); a0=abs(Z); d=abs(1-Z*Z); t=(2*a0*r+r*r)/d; assert t<1; L=-(1-t).log(); rx=4/s.um*r/(d*(1-t)); x0=4*Z.atanh()/s.um-1; tn=lambda m:m.tan()/m; Kf=lambda x:(x.tan()/x-1)/(x*x); zero=(z0==0)
        Tm=s.tay(s.pg,x0,rx); cm=[sum((p*ab(c) for p,c in zip(row,s.cm)),I0) for row in Tm]; mc=abs(cm[0]); dm=sum((abs(x) for x in cm[1:]),arb(0)); assert dm<.5*mc
        sg=(ab(s.ro)*(1-Z*Z).log()).exp(); ex=(ab(s.ro)*L).exp(); sgu=abs(sg)*ex; mlo=mc-dm; rmax=a0+r; assert rmax*(mc+dm)<1.5; o=dict(q=sgu/mlo,mB=mc+dm,rmax=rmax,gT=Tm,AT=s.tay(s.pA,x0,rx))
        muc=Z*cm[0]; dmu=a0*dm+r*(mc+dm); am=abs(muc); c0c=acb(1) if zero else muc.tan()/muc; dc=tn(am+dmu)-(1 if zero else tn(am)); Kc=acb(arb(1)/3) if zero else (c0c-1)/(muc*muc); dK=Kf(am+dmu)-(arb(1)/3 if zero else Kf(am)); assert dK<.8*abs(Kc)
        cu,cl=abs(c0c)+dc,abs(c0c)-dc; o['cu'],o['cl']=cu,cl; kp=c0c*c0c-Kc; dkp=2*abs(c0c)*dc+dc*dc+dK; assert dkp<abs(kp); o['dc'],o['c0c']=dc,c0c
        a=[cu*cu*sgu/(mlo*mlo*(abs(kp)-dkp))]; be=[sg.real-abs(sg)*(ex-1)]; bs=[sgu]; o['ms']=cu/(mlo*mlo*(abs(Kc)-dK))
        if K1:
            iv=sg/(cm[0]*Z); e1=ex/((1-dm/mc)*(1-r/a0))-1; ai=abs(iv)
            for y in solve_roots(c0c,K1):
                ya=abs(y); dy=arb('1.35')*dc/(cl*cl*ya); assert dy<.1*ya and (cl*arb('.9')*ya)**2>arb('5.7')*(cu+1); yu,yl=ya+dy,ya-dy; a.append(rmax*cu*cu*yu/((cl*yl)**2-cu-1)*sgu/mlo); be.append((y*iv).real-(ya*ai*e1+dy*ai*(1+e1))); bs.append(yu*ai*(1+e1))
            o['ivu']=ai*(1+e1)
        o['a'],o['be'],o['bs']=B(fa(a).hi()),B(fa(be).lo()),B(fa(bs).hi()); return o
    def disc(s,z0,dl,K1,M=40):
        ro=1.3*dl; ro2=3.6*dl; r3=.8*ro2; r5=.75*r3; n=s.n; I=np.eye(n); dA,rA,r3A,r5A=ab(dl),ab(ro),ab(r3),ab(r5); Z=acb(z0.real,z0.imag); zero=(z0==0); L=range(M); ze=[(acb(0,2)*PIa*j/(2*M)).exp() for j in range(2*M)]; zs=[Z+rA*ze[2*j+1] for j in L]
        WD=stack([fa([ze[(-(2*j+1)*k)%(2*M)]/M for j in L]) for k in L]); rp=cat([S1(rA**(-k)) for k in L]).reshape(M,1); co_=lambda Y:((WD@Y.reshape(M,-1))*rp); dp=cat([S1(dA**k) for k in L]).reshape(1,M)
        geo=lambda x,R:sum(((x/R)**k for k in L),arb(0)); al=lambda R:(rA/R)**M/(1-(rA/R)**M); f5=S1(al(r5A)*geo(dA,r5A)+(dA/r5A)**M/(1-dA/r5A)); wsum=lambda Cf:B((dp@B(Cf.hi()))[0].hi())
        def sup(Y,Bd): y=B((wsum(co_(Y))+Q.v(Bd).reshape(-1)*f5).hi()).reshape(Y.shape[1:]); return y
        F={k:[] for k in 'th g sn co V iV a0 b0 r0 dg q mT ms ic'.split()}; AK=[];Tl=[];ka=[];kb=[];E0=[];iqs=[];Chs=[]; cg=B(s.cg)
        for z in zs:
            Kb,ms,a,b,c0,q,T=s.Kbm(z,K1); g=(fa(T).reshape(1,-1)@cg)[0]; t=Kb@g; z3,z2=z**3,z*z; ts=ta(t); snA=[(z3*x).sin()/z3 for x in ts]; coA=[(z3*x).cos() for x in ts]; sn,co=fa(snA),fa(coA); q3=S1(3*q); hs=sn*s.h; V1=q3*(hs.cumsum()-hs/2); V=S1(1-z2)+S1(z2)*V1; iV=V.inv(); ic=S1(1/c0); iz2=S1(1/z2)
            e0=q3*co; a0=(co*iV-ic)*iz2; b0=sn*iV*iV; TA=T[:s.pA+1]; A=(fa(TA).reshape(1,-1)@s.cAr)[0].reshape(n,n)+I; AK.append(A@Kb); Tl.append(TA); ka.append(fa(a)); kb.append(fa(b)); E0.append(e0)
            for k,v in dict(th=t,g=g,sn=sn,co=co,V=V,iV=iV,a0=a0,b0=b0,r0=g-(sn*iV-t*ic)*iz2,dg=cat([2*g[0],g[1:]-g[:-1],-g[-1]]),q=S1(q).reshape(1),mT=((iV[-1]-ic)*iz2).reshape(1),ms=S1(ms).reshape(1),ic=ic.reshape(1)).items(): F[k].append(v)
            iqs.append(q/z); Chs.append((q-1/s.m0)/z)
        C=s.scal(z0,r3A,K1); assert (C['be'].m>0).all(),'β (crude)'; R=C['rmax']; R3=S1(R**3); RB=S1(R); az=abs(Z)
        tm=lambda T,cf:B(sum((abs(fa(row).reshape(1,-1)@cf)[0].hi() for row in T),0.)*(1+40*Q.U)); gB=tm(C['gT'],cg); cs=(C['a']/C['be']); msB=S1(C['ms'])+2*cs.sum(); KB_=B((s.absK(cs,C['be'])+Q.diag(B(np.full(n,float(msB.hi()))))).hi()); tB=B((KB_@gB).hi()); snB=B((Q.sinh(R3*tB)/R3).hi()); coB=B(Q.cosh(R3*tB).hi()); qB=S1(C['q']); hs=snB*s.h; V1B=3*qB*(hs.cumsum()); VB=B((1+RB*RB*(1+V1B)).hi())
        Cv=co_(stack(F['V'])); p5=cat([S1(r5A**k) for k in range(1,M)]).reshape(1,-1); iV5=abs(Cv[0])-(p5@B(Cv[1:].hi()))[0]-VB*S1(al(r3A)*geo(r5A,r3A)+(r5A/r3A)**M/(1-r5A/r3A)); iV5=B(iV5.lo()); o={}; assert (iV5.m>0).all(),'lower bound of V'; o['Vmin']=float(iV5.m.min())
        rl=r5A if zero else az-r5A; il2=S1(1/(rl*rl)); iVB=1/iV5; ic=S1(1/C['cl']); a0B=B(((coB*iVB+ic)*il2).hi()); b0B=B((snB*iVB*iVB).hi()); e0B=B((3*qB*coB).hi()); AB=B((tm(C['AT'],s.cAr).reshape(n,n)+I).hi()); AKB=B((AB@KB_).hi())
        q_=(AKB*b0B)*1.; cu=B(q_.m[:,::-1],q_.r[:,::-1]).cumsum(1); XB=B((B(I)+AB+AKB*a0B+B(cu.m[:,::-1],cu.r[:,::-1])*s.h*e0B).hi())
        for k,b_ in dict(th=tB,g=gB,sn=snB,co=coB,iV=iVB,a0=a0B,b0=b0B,r0=gB+(snB*iVB+tB*ic)*il2,dg=cat([gB,0.])+cat([gB[0],gB]),q=qB,mT=(iVB[-1]+ic)*il2,ms=msB,ic=ic).items(): t=sup(stack(F[k]),b_); o[k]=t[0] if k in('q','mT','ms','ic') else t
        o['XB']=float(XB.sum(1).max()); o['AK']=B(np.zeros((n,n))); Ao,Ko,Xo=[np.zeros((n,n)) for _ in range(3)]; TT=stack([fa(t) for t in Tl])
        for i in range(0,n,71):
            nr=min(71,n-i); a=mm(TT,s.cAr[:,i*n:(i+nr)*n]).reshape(M,nr,n); L=[]
            for j in L_(M):
                k=AK[j][i:i+nr]; q=k*F['b0'][j]; cu=q[:,::-1].cumsum(1)[:,::-1]; t=(cu-q/2)*s.h; L.append(a[j]-k*F['a0'][j]+t*E0[j])
            Ao[i:i+nr]=up(sup(a+I[i:i+nr],AB[i:i+nr])); Ko[i:i+nr]=up(sup(stack([x[i:i+nr] for x in AK]),AKB[i:i+nr])); Xo[i:i+nr]=up(sup(stack(L),XB[i:i+nr]))
        o['A'],o['AK'],o['X']=B(Ao),B(Ko),B(Xo); o['f3']=float(f5)
        o['a']=sup(stack(ka),C['a']); Cb=co_(stack(kb)); tail=C['bs']*f5; o['bs']=B((wsum(Cb)+tail).hi()); d0=B(np.r_[0.,np.ones(M-1)]); o['be']=B((Cb[0].real-((dp*d0.reshape(1,-1))@B(Cb.hi()))[0]-tail).lo())
        r=dA if zero else az+dA; o['r']=hiS(r); KBn=J.KB
        if zero:
            y0=solve_roots(acb(1),KBn+1); Ch=co_(fa(Chs).reshape(M,1)); dm=wsum(Ch)[0]+(qB+S1(1/s.m0))/S1(r3A)*f5; x=dA*C['mB']; dc=S1(x.tan()/x-1); assert dc<.05; rho=S1(1/(arb(D)*s.m0))-dm; qx=o['q']; Y=fa([t.real for t in y0]); be=Y*rho-B(S1(arb('.35')).hi())*dc/dl*qx
            yr=Y; c1=dc                                                                 # |y_k-y_k⁰|<=.35|c0-1|, and |c0-1|/|z| increases with |z|
        else:
            iq=co_(fa(iqs).reshape(M,1)); iv=S1(C['ivu']); sm=((dp*d0.reshape(1,-1))@B(iq.hi()))[0][0]; rho=iq[0][0].real-sm-iv*f5; Qq=wsum(iq)[0]+iv*f5; yc=solve_roots(C['c0c'],KBn+1); dyl=[arb('1.35')*C['dc']/(C['cl']**2*abs(t)) for t in yc]; assert all(x<.1*abs(t) for x,t in zip(dyl,yc)) and (C['cl']*arb('.9')*abs(yc[0]))**2>arb('5.7')*(C['cu']+1)
            yr=B(fa([t.real-x for t,x in zip(yc,dyl)]).lo()); yi=fa([abs(t.imag)+x for t,x in zip(yc,dyl)]); be=yr*rho-yi*Qq; qx=o['q']; c1=S1(C['cu'])-1
        # |c0²y/(1+c0²y²-c0)| <= 1.02(1/|y|)(1+(bound of |c0-1|)/|y|²) (as in judge_l.py)
        c0m=1+c1; ks=slice(K1,KBn); aa=o['r']*qx*B(1.02*(1+2*Q.U))*(1/yr)*(1+c0m/(yr*yr)); o['as']=B(aa[ks].hi()); o['bes']=B(be[ks].lo()); o['crem']=B((o['r']*qx*B(1.05*(1+2*Q.U))*yr[KBn]/be[KBn]*S1(1/(PIa*PIa*(KBn+arb('.5'))))).hi()); o['berem']=B(be[KBn].lo())
        return o
L_=range
