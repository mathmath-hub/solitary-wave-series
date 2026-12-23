"""Small waves with explicit constants: collects sA.log, sB.log (smallcert.py) and proves the statements for |ε|<=0.3. All in Arb."""
import json,sys,os
from flint import arb,acb,ctx
import smallcert as C; from resid import residual,qpolys
ctx.prec=100; pi=arb.pi(); P=C.P; a=arb('.3'); e0=arb('.3'); Kc=arb(10); up=lambda x:arb(float(arb(x).upper())*(1+1e-15)); A=lambda q:arb(q.numerator)/arb(q.denominator)
c1,c2=arb('1.2'),arb('1.5')
def rays(th):
    """|z²/((p-1)(3+c1 z))|<=1 and |p/(1+c2 z)|<=1 on the ray arg z=th"""
    d=acb(arb(0),th).exp(); N=6000; t0=arb('.1'); cs=th.cos()                       # t<=0.1: |3q-1|<=.07t², |p-1|<=.34t², from q=Σ2/(z²+m²π²): 3Σ2/(m²π²(m²π²-.01))<.0668, Σ2/(m²π²-.01)<.3338
    assert c1/3*cs>arb('.07')*t0*(1+c1/3*cs*t0) and c2*cs>arb('.34')*t0
    for i in range(N):
        t=t0+(30-t0)*arb((2*i+1)/(2*N),1.00001/(2*N)); z=d*t; q,_=C.qf(z); p,_=C.pf(z)
        assert abs(q*(3+c1*z))>1 and abs(1+c2*z)>abs(p),(float(t.mid()),abs(q*(3+c1*z)),abs(p/(1+c2*z)))
    # |z|>=30: p=z(1+δ), |δ|<=2e^{-2Re z}/(1-e^{-2Re z}); |3+c1 z|>=c1|z|, |1+c2 z|>=c2|z| as Re z>0
    E=(-60*th.cos()).exp(); dl=2*E/(1-E); assert c1*(1-dl-arb(1)/30)>1 and c2>1+dl
def S0poly():                                                                    # S_n(0)
    from ser import series; return [A(sum(u.values())) for u in series(P)]
def run(case):
    L=[json.loads(x) for x in open('records/s%s.log'%case) if x[0]=='{']; s=C.Cert(case); need=len(s.cells(C.DEL)); assert sorted(x['j'] for x in L)==list(range(need)),'cells missing'
    qc=arb(max(x['q'] for x in L)); Mm=arb(max(x['M'] for x in L)); psi=arb(s.psi)
    if case=='A': th=[pi/2-psi,-psi]; smin=(2*(pi/2-psi)).sin()
    else: th=[arb('.1')]; smin=arb(1)
    for t in th: rays(t)
    b0=e0*e0*arb('.34')+1; al=arb('.34')
    Mbd=lambda k:b0*(3+c1*e0*k)/(k*k)/(1-al*(3+c1*e0*k)/(k*k))                  # |M(κ)|, decreasing in κ
    assert Mm>Mbd(Kc); QS=qpolys(P); b=pi*psi.cos()
    import resid; from ser import fact
    def mom(i,b): return 2*arb(2)*2*arb(fact(i+1))*(1-arb(2)**(-(i+2)))*arb(i+2).zeta()/b**(i+2)
    Sm=lambda i,b:sum((e0**(2*n_)*abs(A(q))*mom(i+2*l,b) for n_ in range(P+1) for l,q in enumerate(QS[n_])),arb(0))      # ∫_R κ^i |S_a|
    # column κ'>=0, row κ=κ'-d: the kernel of L is bounded by M(κ)(3+2c2e0(|κ|+|d|))|S_a(d)|, the ratio of the weights by 1+a|d|
    def tl(l,d0):                                                                # ∫_{d>d0}(1+a d)d^l|S_a(d)|, one side
        return min(((-(1-t)*b*d0).exp()*(Sm(l,b*t)+a*Sm(l+1,b*t))/2 for t in ([arb(1)] if d0==0 else [arb(j)/20 for j in range(2,20)])),key=lambda x:float(x.upper()))
    uv=lambda k:(3+2*c2*e0*k,2*c2*e0); Mk=lambda k:Mm if k<1.5 else min(Mm,Mbd(arb(k)),key=lambda x:float(x.upper()))
    R=arb(float(s.colR.max())); rho=lambda k:arb(float(s.colR[max(0,int(k/C.h)-1):].max()))
    out=lambda d0:Mbd(Kc)*(uv(Kc)[0]*tl(0,d0)+uv(Kc)[1]*tl(1,d0))                # rows beyond Kc on one side
    Tb=out(arb(0))+out(Kc)                                                       # column |κ'|<=Kc, rows |κ|>Kc
    # column κ'>Kc: rows κ>κ' and κ<-Kc (R does not act), rows between: M(κ'-d)<=Mk(Kc-d), summation by parts over shells of width 1/4
    far=out(arb(0))+out(Kc); wa=wb=arb(0)
    for i in range(41):
        lo=max(0.,10-(i+1)/4); f=(1+rho(lo))*Mk(lo) if i<40 else (1+R)*Mm; u,v=uv(arb(lo) if i<40 else Kc); na=max(wa,up(f*u),key=float); nb=max(wb,up(f*v),key=float); d0=arb(i)/4
        far+=(na-wa)*tl(0,d0)+(nb-wb)*tl(1,d0); wa,wb=na,nb
    q=max(up(qc+Tb),up(far),key=float); N0=up(1+R)
    x0=arb(2); Q=max(up(Mm/2*(3+2*c2*a*x0)),up(Mbd(x0)/2*(3+2*c2*a*x0)),key=float)
    cf,_=residual(P,psi,smin,Mm,e0,a); Cr=up(sum((v*e0**(2*m-2-2*P-2) for m,v in cf.items()),arb(0)))
    Cu=up(2*N0*Cr/(1-q)); u=Cu*e0**(2*P+2); r=N0*Cr*e0**(2*P+2); assert q<1 and r+q*u+N0*Q*u*u<u; ub=(1-q)/(2*N0*Q); assert u<ub
    print(case,'q cells %.4f rows>K %.4f columns>K %.4f -> q=%.4f'%tuple(map(float,(qc,Tb,far,q))),'N0=%.3f Q=%.3f M<=%.3f'%(float(N0),float(Q),float(Mm)),'residual <= %.3g|ε|^%d'%(float(Cr),2*P+2),'|S(0)-poly| <= C|ε|^%d, C=%.4g'%(2*P+2,float(Cu)),'(%.2e at 0.3)'%float(u),'uniqueness radius %.4f'%float(ub),flush=True); return Cu,Mm
if __name__=='__main__':
    CA,_=run('A'); CB,_=run('B')
    Cu=max(CA,CB,key=float); Sn=S0poly(); bl=lambda r:acb(arb(0,float(arb(r).upper())),arb(0,float(arb(r).upper()))); J=acb(0,1)
    # (I) results from the small waves alone: |ε|=0.3 and the imaginary axis
    dS=Cu*e0**(2*P+4)                                                            # |α-α_0|<=dS, α_0 the partial sum; |σ-σ_0|<=3 max|√(1-2α/F²)| dS<=3.2 dS
    def parts(e):
        e2=e*e; s2=acb(0)
        for k_ in range(P,-1,-1): s2=s2*e2+Sn[k_]
        F2=e.tan()/e; al=e2*s2; y=2*al/F2; assert abs(y)+2*dS/abs(F2)<arb('.07'); m=acb(y.real.mid(),y.imag.mid()); r=abs(y-m); w_=(1-m).sqrt(); w_=w_*w_*w_+bl(r*arb('1.6')); return al,1-F2*w_          # centre values; the remainders dS and 3.2 dS are added in isq
    def isq(x,ex): m=acb(x.real.mid(),x.imag.mid()); r=(arb(float(abs(x-m).upper()))+ex/(e0*e0))*(1+arb(2)**-50); assert abs(m)>2*r and x.real>0; v=(1-r/abs(m)).sqrt(); d=r/(abs(m)*abs(m).sqrt()*v*(1+v)); return 1/m.sqrt(),d      # x^{-1/2}, tighter than acb.sqrt
    ma=mz=-9.; N=int(os.environ.get("NA","20000"))
    for i in range(N):
        t=pi/2*arb((2*i+1)/(2*N),1.00001/(2*N)); e=acb(arb(0),t).exp()*e0; al,z2=parts(e); ei=acb(arb(0),-t).exp()/e0; e2=ei*ei; xa,da=isq(al*e2,dS); xz,dz=isq(z2*e2,arb('3.2')*dS); ma=max(ma,float(((ei*xa).real+da/e0).upper())); mz=max(mz,float(((ei*xz).real+dz/e0).upper()))
    # imaginary axis: the partial sums are real; only the remainder contributes: |δS|<=C κ^{2P+2}, |δσ|<=3.2 κ²|δS|
    ia=arb(3).sqrt()*arb('.6')*3*Cu*e0**(2*P+1); iz=arb('1.5').sqrt()*arb('.6')*arb('1.5')*arb('3.2')*Cu*e0**(2*P+1)
    print('on |ε|=0.3: Re 1/√α <= %.5f, Re 1/z <= %.5f; on the imaginary axis <= %.4f, %.4f'%(ma,mz,float(ia),float(iz))); al0,z0=arb('.03'),arb('.245'); assert max(ma,float(ia))<float((1/al0.sqrt()).lower()) and max(mz,float(iz))<float((1/z0).lower()); print('=> α<0.03, z<0.245, μ<0.3 proved')
    # (II) boundary of Δ_0.995 with |z|<=0.236.  z=√(2/3) ε(1+h), 1/√α=(√2/z)(1+h'), |h|<=h1|ε|², |h'|<=h2|ε|².
    # Without the remainder, h/ε² and h'/ε² are analytic in w=ε², |w|<=0.09: maximum on |w|=0.09 (conjugate symmetry).  The remainder is added; it is largest at |ε|=0.3.
    w0=e0*e0; dG=arb('1.5')*arb('3.2')*dS/w0; dT=3*dS/w0; h1=h2=arb(0); N=50000; ptb=lambda x,r:r/(abs(x).sqrt()*(1-r/abs(x)).sqrt()*(1+(1-r/abs(x)).sqrt()))      # |√(x+δ)-√x|, |δ|<=r
    sq=lambda x:(lambda m:m.sqrt()+bl(ptb(m,abs(x-m)*(1+arb(2)**-50))))(acb(x.real.mid(),x.imag.mid()))
    for i in range(N):
        t=pi/2*arb((2*i+1)/(2*N),1.00001/(2*N)); e=acb(arb(0),t).exp()*e0; ei=acb(arb(0),-t).exp()/e0; e2=ei*ei; al,z2=parts(e); G=arb('1.5')*z2*e2; T3=3*al*e2; assert G.real>arb('.5') and T3.real>arb('.5')
        r=G/T3; dr=(dG+abs(r)*dT)/(abs(T3)-dT); h1=max(h1,up((abs(sq(G)-1)+ptb(G,dG))/w0),key=float); h2=max(h2,up((abs(sq(r)-1)+ptb(r,dr))/w0),key=float)
    print('h1=%.4f h2=%.4f'%(float(h1),float(h2)))
    z1=arb('.236'); D=arb('.995'); s15=arb('1.5').sqrt(); hb=h1/(1-h1*w0); lam=hb*(arb('1.3')*z1)**2
    assert s15*z1*(1+lam)<e0 and s15*(1+lam)<arb('1.3') and hb*arb('1.69')*z1<1/D                                       # Rouché: one ε with |ε-√1.5 z|<=λ√1.5|z|, inside |ε|<=0.3; Re ε>0 since Re z/|z|=|z|/D
    Rm=1/s15*(1/D+hb*arb('1.69')*z1); Ra=arb(2).sqrt()*(1/D+h2*arb('1.69')*z1); print('|z|<=0.236 on the circle: Re 1/μ <= %.4f, Re 1/√α <= %.4f'%(float(Rm.upper()),float(Ra.upper()))); assert Rm<1 and Ra<1/arb('.4').sqrt()
    # the other inequalities: |arg ε/z|<=asin λ, α/z²=(1+h')^{-2}/2, (F²-1)/z²=φ(ε)(ε/z)², |φ-1/3|<=0.14|ε|²
    k2=h2*w0; f=arb('.14')*w0; assert lam<arb('.1') and k2<arb('.1') and 2*lam.asin()+(3*f).asin()<pi/4; print('=> OK for μ<1, α<0.4 on |z|<=0.236')
