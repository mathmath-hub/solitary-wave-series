"""The function check of box.py / box2.py in ball arithmetic (ball.py). All rounding errors are bounded here.
sc=False: unknowns (k0,b,H_n); sc=True: scaling for nearly sinusoidal waves (h_n/h, k0/h², includes h=0).
See Section 5 of the paper. Approximate solutions and preconditioners come from the floating-point code in box.py/box2.py; they are candidates only and need not be accurate."""
import numpy as np
from flint import acb,arb,ctx
from ball import *
import box, box2
WK,WB,C0=0.25,0.6,0.34; KE,RR=16,4; SL=1+1e-9
ctx.dps=40
WE,ZE=dft(KE); WH={9:dft(9),12:dft(12)}
# e^{-x} (0<=x<=60): table from arb times Taylor polynomial, relative error < 1e-13
_T=np.array([float((-arb(k)/1024).exp().mid()) for k in range(60*1024+2)])
def em(x):
    x=np.minimum(np.asarray(x,float),60.); k=np.floor(x*1024).astype(int); f=x-k/1024.; return _T[k]*(1-f*(1-f/2*(1-f/3*(1-f/4))))
def gmin(xlo,zlo):   # as box.gmin, minus a margin 1e-9
    if xlo<7.9:
        xs=XG[np.searchsorted(XG,xlo,side='right')-1:].copy(); xs[0]=xlo; E=EG[-len(xs):].copy(); E[0]=em(xlo)
    else: xs=np.array([xlo,xlo+1]); E=em(xs)
    B1=E*C0*xs; E2=E*E; B2=(1-E2)/2-(1+E2)/(2*zlo)
    return min(np.maximum(np.minimum(B1[:-1],B1[1:]),B2[:-1]).min(),B2[-1])-1e-9
XG=np.arange(0,8.01,.05); EG=em(XG)
def _ub(x): return float(x.upper())*(1+1e-15)
def G_(z): return (z.cosh()-z.sinh()/z)/(z*z)
def phimin(r):       # 0.93 combines 0.95 from lemma.py (2) with the ring width 1/120 (e^{1/120}<1.0084)
    return 0.93*(1-1e-12)*float((3*(-arb(r)).exp()*G_(arb(r))).lower()) if r>1e-3 else 0.92
box.gmin=gmin; box.phimin=phimin        # mus() is taken from box.py
mus_=lambda *a:box.mus(*a)*SL
def mults(e0,de,M,exp):   # c,d,s and the main part g of λ at KE points of the circle (computed in arb, rounded to balls)
    ctx.dps=40; R=[[],[],[],[]]; th=[]
    for j in range(KE):
        e=acb(e0.real,e0.imag)+arb(de)*acb(0,arb(2*j)/KE*arb.pi()).exp(); f=(-e).exp() if exp else acb(1); q=acb(1); row=[[],[],[],[]]; th.append([1/f])
        for n in range(M+1):
            if n==0: v=(acb(1),acb(0),acb(1),acb(0))
            else:
                q=q*f; z=e*n; C,S=z.cosh(),z.sinh(); v=(C*q,S*q,S/z*q,2*(C-S/z)/(e*e)*q)
            for t in range(4): row[t].append(v[t])
        for t in range(4): R[t].append(row[t])
    return [fromacb(r) for r in R],fromacb(th)[:,0],
def two(a,odd=False):
    f=a.rev(); f=f[:,:f.shape[1]-1]; return cat([-f if odd else f,a],1)
def col(a): return a[:,None]
def system(m,k0,b,H,e2,w,N,L,M,sc,sg=-1):
    """r, DF, α1..α3. All arguments are Balls (sg=1: majorant with nonnegative arguments)"""
    c,d,s,g=m; C,S,D=two(c[:,:N+1]*H),two(s[:,:N+1]*H),two(d[:,:N+1]*H,sg==-1)
    e2=col(e2); be=1+e2*col(b); k=col(k0); w=col(w); w2=w*w; w3=w2*w
    p=lambda a:pad(a,N); q=conv(C,C,2*N)+sg*conv(D,D,2*N); SC=conv(S,C,2*N); SD=conv(S,D,2*N); Sq=conv(S,q,3*N)
    l0=2*C+sg*4*(be*S); e4k=2*(k*e2*e2)
    a1=w*p(l0)+sg*4*(w2*(be*(e2*SC)))+w3*(e4k*p(C)); a2=w*(sg*2*p(D))+4*(w2*(be*(e2*SD)))+w3*(sg*(e4k*p(D))); a3=w*(sg*4*(be*p(C)))+w2*(sg*2*(be*(e2*q)))
    t=2*(e2*k*w2); a1.m[:,2*N]+=t.m[:,0]; a1.r[:,2*N]=(a1.r[:,2*N]+t.r[:,0]+2*U*np.abs(a1.m[:,2*N]))*UP
    def fit(a):
        K=(a.shape[1]-1)//2; a=a[:,K:]; n=M+1-a.shape[1]
        return a[:,:M+1] if n<=0 else Ball(np.pad(a.m,((0,0),(0,n))),np.pad(a.r,((0,0),(0,n))))
    fq,fSC,fSq,fC,fS=map(fit,(q,SC,Sq,C,S)); Q=fq+sg*4*(be*fSC); P=be.shape[0]
    r=w*Q+w2*(sg*2*(be*(e2*fSq)))+k*(2*(w2*(e2*fC))+w3*(e2*(e2*fq)))
    r0=(Q[:,:1]+w*(sg*2*(be*(e2*fSq[:,:1])))+k*(w2*(e2*(e2*fq[:,:1])))+k) if sc else r[:,:1]+k
    lin=(g[:,:N+1]+sg*2*(col(b)*s[:,:N+1]))*H; lin=Ball(np.pad(lin.m,((0,0),(0,M-N))),np.pad(lin.r,((0,0),(0,M-N))))
    r=r+lin; r=cat([r0,r[:,1:]],1)
    ck=2*(w2*(e2*fC))+w3*(e2*(e2*fq)); ck0=1+(w2*(e2*(e2*fq[:,:1])) if sc else ck[:,:1]); ck=cat([ck0,ck[:,1:]],1)
    cb=sg*2*fS+w*(sg*4*(e2*fSC))+w2*(sg*2*(e2*(e2*fSq)))
    if sc: cb=cat([sg*4*(e2*fSC[:,:1])+w*(sg*2*(e2*(e2*fSq[:,:1]))),cb[:,1:]],1)
    W=M+L; K=2*N; pd=lambda a:pad(a,W-K); A1,A2,A3=pd(a1),pd(a2),pd(a3); nn=np.arange(M+1)[:,None]; jj=np.arange(2,L+1)[None,:]; im=nn-jj+W; ip=nn+jj+W
    J=(A1[:,im]+A1[:,ip])*c[:,None,2:L+1]+(A3[:,im]+A3[:,ip])*s[:,None,2:L+1]+(A2[:,im]+(1 if sg==1 else -1)*A2[:,ip])*d[:,None,2:L+1]
    if sc:
        b1=p(l0)+w*(sg*4*(be*(e2*SC)))+w2*(e4k*p(C)); b2=sg*2*p(D)+4*(w*(be*(e2*SD)))+w2*(sg*(e4k*p(D))); b3=sg*4*(be*p(C))+w*(sg*2*(be*(e2*q)))
        b1,b2,b3=pd(b1),pd(b2),pd(b3); i0,i1=W-jj[0],W+jj[0]
        z=(b1[:,i0]+b1[:,i1])*c[:,2:L+1]+(b3[:,i0]+b3[:,i1])*s[:,2:L+1]+(b2[:,i0]+(1 if sg==1 else -1)*b2[:,i1])*d[:,2:L+1]
        J=cat([z[:,None,:],J[:,1:,:]],1)
    i=np.arange(2,L+1); dg=J[:,i,i-2]+g[:,2:L+1]+sg*2*(col(b)*s[:,2:L+1]); J=Ball(J.m.copy(),J.r.copy()); J.m[:,i,i-2]=dg.m; J.r[:,i,i-2]=dg.r
    J=cat([ck[:,:,None],cb[:,:,None],J],2)
    return r,J,(a1,a2,a3)
def check(e0,de,h0,dh,N,L,rho,exp=True,x0=None,sc=False,verbose=False):
    F=box2 if sc else box; KH=12 if sc else 9; M=L+3*N; assert L>=N and (not sc or L>=2*N); e0=complex(e0); rho=rho*(1-1e-11)
    x,ok=F.newton(e0,h0,x0,N,exp)
    if not ok: return False,0,0,None
    pts={}
    for a,b in [(1,0),(-1,0),(0,1),(0,-1),(1,1),(-1,-1)]:
        y,ok=F.newton(e0+a*.5*de,h0+b*.5*dh,x,N,exp)
        if not ok: return False,0,0,None
        pts[a,b]=y
    p10=pts[1,0]-pts[-1,0]; p01=pts[0,1]-pts[0,-1]; p20=2*(pts[1,0]+pts[-1,0]-2*x); p02=2*(pts[0,1]+pts[0,-1]-2*x); p11=((pts[1,1]+pts[-1,-1]-2*x)/2-.25*p20-.25*p02)*4
    X=(x,p10,p01,p20,p02,p11); WHm,ZH=WH[KH]; Mm=max(L,N)
    m16,th=mults(e0,de,Mm,exp); ix=np.repeat(np.arange(KE),KH); m=[a[ix] for a in m16]
    u=ZE[ix]; v=Ball(np.tile(ZH.m,KE),np.tile(ZH.r,KE)); e=e0+de*u; h=h0+dh*v; U_,V_=u[:,None],v[:,None]
    xb=B(x[None,:])+U_*p10[None,:]+V_*p01[None,:]+(U_*U_)*p20[None,:]+(V_*V_)*p02[None,:]+(U_*V_)*p11[None,:]
    th=th[ix]; H1=th if sc else h*th; H=cat([Ball(np.zeros((len(ix),1))),H1[:,None],xb[:,2:]],1); w=h if sc else Ball(np.ones(len(ix)))
    r,J,al=system(m,xb[:,0],xb[:,1],H,e*e,w,N,L,M,sc)
    # preconditioner: cubic Taylor polynomial of 1/λ̂ (a candidate only, floating point)
    up=.5*np.exp(2j*np.pi*np.arange(16)/16); _,_,sm,gm=box.mults(e0+de*up,L,exp); lam=gm-2*(x[1]+up*p10[1]+up*up*p20[1])[:,None]*sm; lam[:,:2]=1
    pc=(np.fft.fft(1/lam,axis=0)/16)[:4]/(0.5**np.arange(4))[:,None]
    p=B(pc[0][None,:])+U_*pc[1][None,:]+(U_*U_)*pc[2][None,:]+(U_*U_*U_)*pc[3][None,:]
    def four(a):   # two-dimensional Fourier coefficients
        s=a.shape[1:]; t=Ball(a.m.reshape((KE,KH)+s),a.r.reshape((KE,KH)+s)); t=dot(WE,t); t=Ball(np.moveaxis(t.m,1,0),np.moveaxis(t.r,1,0)); return dot(WHm,t)   # (KH,KE,...)
    def lead(A,a): # multiply the second axis (rows) by A
        t=Ball(np.moveaxis(a.m,2,0),np.moveaxis(a.r,2,0)); t=dot(A,t); return Ball(np.moveaxis(t.m,0,2),np.moveaxis(t.r,0,2))
    Jc=four(J[:,:L+1,:]*p[:,:,None]); A=np.linalg.inv(Jc.m[0,0]); Jn=lead(A,Jc); I=np.zeros(Jn.shape); I[0,0]=np.eye(L+1); Bm=(Jn-I).ab().sum((0,1))
    Yv=lead(A,four(r[:,:L+1]*p)).ab().sum((0,1)); Jt=four(J[:,L+1:,:]).ab().sum((0,1)); Yt=four(r[:,L+1:]).ab().sum((0,1))
    g3=[four(q).ab().sum((0,1)) for q in ((al[0]+al[1])*.5,(al[0]-al[1])*.5,al[2])]
    # aliasing: majorant on the circle of 4 times the radius (upper bounds from arb)
    eR=arb(abs(e0)*(1+1e-15))+RR*arb(de); tR=(arb(RR)*arb(de)-arb(e0.real)) if exp else arb(0); lo=arb(abs(e0)*(1-1e-15))-RR*arb(de); mR=[[],[],[],[]]
    for n in range(Mm+1):
        if n==0: q=(1.,1.,1.,0.)
        else:
            z=eR*n; f=(tR*n).exp(); a=((1+(2*tR*n).exp())/2) if exp else z.cosh(); s=f*z.sinh()/z; g=2*n*n*f*G_(z); s,g=_ub(s),_ub(g)
            if exp and lo>0: zl=lo*n; s=min(s,_ub(a/zl)); g=min(g,_ub(2*n*n*a*(1+1/zl)/(zl*zl)))
            q=(_ub(a),_ub(a),s,g)
        for t in range(4): mR[t].append(q[t])
    mR=[Ball(np.array([q])) for q in mR]; ax=[np.abs(q)*(1+1e-14) for q in X]; xa=(ax[0]+RR*ax[1]+ax[2]+RR*RR*ax[3]+ax[4]+RR*ax[5])*SL; hm=(h0+dh)*(1+1e-15)
    # |e^{ε}| is at most e^{max Re ε}
    f1=_ub((arb(e0.real)+RR*arb(de)).exp()) if exp else 1.
    HR=Ball(np.concatenate([[0,f1*(1 if sc else hm)],xa[2:]])[None,:]); eR=_ub(eR)
    rR,JR,aR=system(mR,B(xa[:1]),B(xa[1:2]),HR,B(np.array([eR*eR*SL])),B(np.array([hm if sc else 1.])),N,L,M,sc,1)
    rR,JR=rR.ab()[0],JR.ab()[0]; aR=sum(q.ab()[0] for q in aR); pR=sum(RR**k*np.abs(pc[k]) for k in range(4))*SL; al_=4*RR**(-KE)*SL; Aa=np.abs(A)*(1+1e-14)
    Bm=Bm+al_*(Aa@(JR[:L+1]*pR[:,None])); Yv=Yv+al_*(Aa@(rR[:L+1]*pR)); Jt=Jt+al_*JR[L+1:]; Yt=Yt+al_*rR[L+1:]; g3=[q+al_*aR for q in g3]
    psup=np.abs(pc).sum(0)*SL; W=np.full(L+1,2.); W[0]=WK; W[1]=WB
    tlo=max(0,abs(e0)-de)*(1-1e-12); thi=min(abs(e0)+de,1/rho)*(1+1e-12); xlo=max(0,e0.real-de*(1+1e-12)); xs_=sum(ax)*SL; bmax=float(xs_[1])
    if thi<=tlo: return True,0,1e9,None
    mu=mus_(L,M+2*N,tlo,thi,xlo,rho,bmax); mut=mu[:M-L]; colA=(W[:,None]*Aa).sum(0)*psup*SL
    Y=((W*Yv).sum()+(2*mut*Yt).sum())*SL; Z=(((W[:,None]*Bm).sum(0)+(2*mut[:,None]*Jt).sum(0))/W).max()*SL
    cA=np.concatenate([colA,2*mu]); xj=(L+1)*max(xlo,rho*tlo*tlo)*(1-1e-12); zj=(L+1)*tlo; ee=float(em(2*xj))*(1+1e-12); sj=min(1,(1+ee)/2/zj*SL) if zj>0 else 1
    a1=g3[0]+ee*g3[1]+sj*g3[2]; a1p=g3[1]+ee*g3[0]+sj*g3[2]; ce=2*N; zt=0; n=np.arange(len(cA))
    for j in range(L+1,L+2*N+2):
        i=n-j+ce; q=n+j+ce; zt=max(zt,(cA*(np.where((i>=0)&(i<=4*N),a1[np.clip(i,0,4*N)],0)+np.where(q<=4*N,a1p[np.clip(q,0,4*N)],0))).sum()/2)
    zt=max(zt,mu[1:].max()*max(a1.sum(),a1p.sum()))*SL; Zt=max(Z,zt)
    # second and higher order: polynomial with nonnegative coefficients (p[k] is the coefficient of r^k)
    mc=1. if exp else _ub(arb(L*thi).cosh()); f1=_ub(arb(thi).exp()) if exp else 1.; hh=hm if sc else 1.; E2=thi*thi*SL
    c=np.array([2*mc*(f1*(1 if sc else hm)+xs_[2:].sum())*SL,mc]); k=np.array([xs_[0],1/WK]); b=np.array([xs_[1],1/WB]); be=np.array([1+E2*b[0],E2*b[1]]); PM=np.convolve
    def ad(*t): 
        n=max(map(len,t)); return sum(np.pad(q,(0,n-len(q))) for q in t)
    c2=PM(c,c); q=2*c2; bs=2*PM(b,c); Q=ad(q,4*PM(be,c2)); T3=2*E2*PM(be,PM(c,q))
    g1=ad(hh*Q,hh*hh*T3,PM(k,ad(2*hh*hh*E2*c,hh**3*E2*E2*q)),bs); nA=max(colA[1:].max()/2,mu.max())
    if sc: poly=ad(nA*g1,colA[0]*ad(Q,hh*T3,hh*hh*E2*E2*PM(k,q)))
    else: nA=max(nA,colA[0]); poly=nA*g1
    poly=poly*SL; K=np.arange(len(poly)); hi=lambda r:(poly[2:]*r**K[2:]).sum()*SL; dhi=lambda r:(K[2:]*poly[2:]*r**(K[2:]-1)).sum()*SL
    rs=np.geomspace(max(Y,1e-12),1,400); good=[q for q in rs if (Y+Zt*q+hi(q))*SL<q and (Zt+dhi(q))*SL<1]; ok=len(good)>0
    if verbose: print(f'e0={e0:.4f} de={de} h0={h0:.4f} dh={dh} Y={Y:.3e} Z={Z:.4f} zt={zt:.4f} nA={nA:.3f} g2={poly[2]:.2f}',ok,good[:1],good[-1:])
    return ok,(good[0] if ok else 0),(good[-1] if ok else 0),dict(x=x,c=X[1:],Y=Y,Z=Z,zt=zt,amp=(c[0]+mc*(good[0] if ok else 0))*E2*hh*SL)
