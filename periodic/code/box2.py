"""Version for nearly sinusoidal waves: unknowns g_n=h_n/h, κ=k0/h²; the equations are divided by h (n>=1) and by h² (n=0). Regular at h=0.
One box: a disc |eps-eps0|<=de times a disc |h1-h0|<=dh. Shows that there is exactly one periodic wave near the approximate solution.
Equations (n=0,1,2,...): λ_n h_n + [c²+d²-4β s c-2βε² s(c²+d²)+k0(2ε²c+ε⁴(c²+d²))]_n + k0 δ_n0 = 0,
 λ_n=2(cosh z - β sinh z/z)/ε²=2 G(z) n² - 2 b sinh z/z, z=nε, β=1+ε²b, G=(cosh z - sinh z/z)/z².
Unknowns x=(k0,b,H_2,H_3,...), H_n=θ_n h_n (θ_n=e^{nε} or 1). h_1=h is given (H_1=θ_1 h).
Norm wk|k0|+wb|b|+Σ2|H_n|. See Section 5 of the paper. This file computes in plain floating point; the proof uses box_iv.py."""
import numpy as np
WK,WB=0.25,0.6
KE,KH,RR=16,12,4.0   # a polynomial of degree <=10 in h, so 12 points are exact
C0=0.34
def Gfun(z):   # (cosh z - sinh z/z)/z² (entire)
    z=np.asarray(z,complex); small=np.abs(z)<1.2; r=np.empty(z.shape,complex)
    zz=np.where(small,z*z,0); s=np.zeros(z.shape,complex); f=1/3; p=np.ones(z.shape,complex)
    for k in range(0,14):  # Σ z^{2k}(2k+2)/(2k+3)!
        s+=p*f; p=p*zz; f=f*(2*k+4)/((2*k+2)*(2*k+4)*(2*k+5))
    zb=np.where(small,1,z); r=np.where(small,s,(np.cosh(zb)-np.sinh(zb)/zb)/zb**2); return r
def sinhc(z):
    z=np.asarray(z,complex); small=np.abs(z)<1e-3; zb=np.where(small,1,z)
    return np.where(small,1+z*z/6+z**4/120,np.sinh(zb)/zb)
def mults(e,M,exp):    # e:(P,) -> coefficients (P,M+1): cosh/θ, sinh/θ, sinhc/θ, and the part 2Gn²/θ of λ
    n=np.arange(M+1); z=e[:,None]*n
    if exp:
        E=np.exp(-2*z); c=(1+E)/2; d=(1-E)/2; th=np.exp(-z)
        big=np.abs(z)>1.2; zb=np.where(big,z,1); s=np.where(big,d/zb,sinhc(np.where(big,0,z))*np.where(big,1,th))
        g=np.where(big,(c-d/zb)/zb**2,Gfun(np.where(big,0,z))*np.where(big,1,th))
    else: c=np.cosh(z); d=np.sinh(z); s=sinhc(z); g=Gfun(z)
    return c,d,s,2*g*n*n
def conv(a,b,M):       # two-sided (P,2Ma+1)*(P,2Mb+1) -> two-sided up to M
    P=a.shape[0]; n=a.shape[1]+b.shape[1]-1; m=1<<int(np.ceil(np.log2(n))) 
    r=np.zeros((P,n),complex)
    for j in range(b.shape[1]): r[:,j:j+a.shape[1]]+=a*b[:,j:j+1]
    c=(n-1)//2
    if M<=c: return r[:,c-M:c+M+1]
    return np.pad(r,((0,0),(M-c,M-c)))
def two(a,odd=False): return np.concatenate([(-a if odd else a)[:,:0:-1],a],1)
def alphas(e,k0,b,H,m,N,hh,abs_=False):
    """from x̄ (support n<=N): α1,α2,α3 (two-sided, up to 2N), q etc. abs_: majorant with absolute values everywhere"""
    c,d,s,_=m; sg=1 if abs_ else -1
    C=two(c[:,:N+1]*H);S=two(s[:,:N+1]*H); D=two(d[:,:N+1]*H,not abs_)
    e2=(e*e)[:,None]; be=1+e2*b[:,None]; k=k0[:,None]; w=hh[:,None]
    q=conv(C,C,2*N)+sg*conv(D,D,2*N)     # d=iΣ..., so d²=-(D*D)
    pad=lambda a:np.pad(a,((0,0),(N,N))); SC=conv(S,C,2*N); SD=conv(S,D,2*N)
    a1=w*(2*pad(C)+sg*4*be*pad(S))+w*w*sg*4*be*e2*SC+w**3*k*2*e2*e2*pad(C); a1[:,2*N]+=(2*e2*k*w*w)[:,0]
    a2=w*sg*2*pad(D)+w*w*4*be*e2*SD+w**3*sg*k*2*e2*e2*pad(D)              # multiplies D_v
    a3=w*sg*4*be*pad(C)+w*w*sg*2*be*e2*q
    return C,D,S,q,SC,a1,a2,a3,be,e2,k,w
def SD_(S,D,N): return conv(S,D,2*N)
def FDF(e,k0,b,H,h1,th1,N,L,M,exp,abs_=False,mm=None):
    """r (P,M+1) and DF (P,M+1,L+1); columns 0=k0, 1=b, 2..L=H_n"""
    m=mults(e,max(L,N),exp) if mm is None else mm; c,d,s,g=m; sg=1 if abs_ else -1; P=len(e)
    C,D,S,q,SC,a1,a2,a3,be,e2,k,w=alphas(e,k0,b,H,m,N,h1,abs_)
    Sq=conv(S,q,3*N); half=lambda a,K:(a[:,(a.shape[1]-1)//2:])[:,:K+1]
    def fit(a): a=half(a,M); return np.pad(a,((0,0),(0,M+1-a.shape[1])))
    r=w*(fit(q)+sg*4*be*fit(SC))+w*w*sg*2*be*e2*fit(Sq)+k*(w*w*2*e2*fit(C)+w**3*e2*e2*fit(q))
    r[:,0]=(fit(q)+sg*4*be*fit(SC)+w*sg*2*be*e2*fit(Sq)+k*w*w*e2*e2*fit(q))[:,0]+k[:,0]   # C_0=0
    r[:,:N+1]+=(g[:,:N+1]+sg*2*b[:,None]*s[:,:N+1])*H
    J=np.zeros((P,M+1,L+1),complex)
    J[:,:,0]=w*w*2*e2*fit(C)+w**3*e2*e2*fit(q); J[:,0,0]=1+(w*w*e2*e2*fit(q))[:,0]
    J[:,:,1]=sg*2*fit(S)+w*sg*4*e2*fit(SC)+w*w*sg*2*e2*e2*fit(Sq); J[:,0,1]=(sg*4*e2*fit(SC)+w*sg*2*e2*e2*fit(Sq))[:,0]
    W=M+L; pd=lambda a:np.pad(a,((0,0),(W-2*N,W-2*N))) if W>2*N else a[:,2*N-W:2*N+W+1]
    A1,A2,A3=pd(a1),pd(a2),pd(a3); nn=np.arange(M+1)[:,None]; jj=np.arange(2,L+1)[None,:]
    im=nn-jj+W; ip=nn+jj+W
    J[:,:,2:]=(A1[:,im]+A1[:,ip])*c[:,None,2:L+1]+(A3[:,im]+A3[:,ip])*s[:,None,2:L+1]+(A2[:,im]+(1 if abs_ else -1)*A2[:,ip])*d[:,None,2:L+1]
    # the row n=0 is divided by h once more; rebuilt with lower powers of h
    B1=2*C+sg*4*be*S+0; P_=2*N; pz=lambda a:np.pad(a,((0,0),(N,N)))
    b1=pz(2*C+sg*4*be*S)+w*sg*4*be*e2*SC+w*w*k*2*e2*e2*pz(C); b2=sg*2*pz(D)+w*4*be*e2*SD_(S,D,N)+w*w*sg*k*2*e2*e2*pz(D); b3=sg*4*be*pz(C)+w*sg*2*be*e2*q
    for j in range(2,L+1):
        J[:,0,j]=0 if j>P_ else (b1[:,P_-j]+b1[:,P_+j])*c[:,j]+(b3[:,P_-j]+b3[:,P_+j])*s[:,j]+(b2[:,P_-j]+(1 if abs_ else -1)*b2[:,P_+j])*d[:,j]
    i=np.arange(2,L+1); J[:,i,i]+=g[:,2:L+1]+sg*2*b[:,None]*s[:,2:L+1]
    return r,J,(a1,a2,a3)
def newton(e,h,x,N,exp,tol=1e-13,it=40):
    e=np.array([e],complex); th=np.exp(e[0]) if exp else 1
    for i in range(it):
        H=np.zeros((1,N+1),complex); H[0,1]=th; H[0,2:]=x[2:]
        r,J,_=FDF(e,x[:1],x[1:2],H,np.array([h],complex),th,N,N,N,exp); dl=np.linalg.solve(J[0],r[0]); x=x-dl
        if np.abs(dl).max()<tol: return x,True
        if not np.abs(x).max()<1e4: break
    return x,False
def gmin(xlo,zlo):     # lower bound of |e^{-z}(cosh z - sinh z/z)| for |z|>=zlo>=2, Re z>=xlo
    xs=np.concatenate([[xlo],np.arange(np.floor(xlo*20)/20+0.05,8.01,0.05)]) if xlo<7.9 else np.array([xlo,xlo+1])
    B1=np.exp(-xs)*C0*xs; B2=(1-np.exp(-2*xs))/2-(1+np.exp(-2*xs))/(2*zlo)
    lo=np.maximum(np.minimum(B1[:-1],B1[1:]),B2[:-1]); return min(lo.min(),B2[-1])
def phimin(r):         # lower bound of |3e^{-z}G(z)| for |z|<=r<=2, Re z>=0 (value at z=r, checked in lemma.py)
    return float((3*np.exp(-r)*Gfun(np.array([r],complex))).real[0])*0.95
def mus(L,Lmax,tlo,thi,xlo,rho,bmax):  # sup 1/|λ̂_n|θ for n=L+1..Lmax; the last entry is for all n>Lmax
    """tlo<=|ε|<=thi, Re ε>=max(xlo, rho|ε|²), divided into intervals of t"""
    ts=np.geomspace(max(tlo,thi/400),thi,60 if tlo<thi/1.5 else 6); 
    out=[]
    for n in list(range(L+1,Lmax+1))+[Lmax+1]:
        w=0
        # the part |z|<=2
        tm=min(thi,2/n)
        if tlo<tm or tlo==0:
            for u,v in zip(np.linspace(tlo,tm,9)[:-1],np.linspace(tlo,tm,9)[1:]):
                low=2*n*n*phimin(n*v)/3-2*bmax; w=max(w,1/low if low>0 else np.inf)
        for a,bb in zip(ts[:-1],ts[1:]):
            if n<=Lmax:
                if n*bb<2: continue
                a2=max(a,2/n); zl=n*a2; x=n*max(xlo,rho*a2*a2)
            else: zl=max(2,n*a); x=max(n*xlo,rho*a*zl)      # all n>Lmax, the part |z|>=2
            g=gmin(x,zl)-bmax*bb*bb/zl
            w=max(w,bb*bb/(2*g) if g>0 else np.inf)
        if ts[0]>tlo and (n*ts[0]>=2 or n>Lmax):   # |ε|<ts[0] and |z|>=2: g>=C0 e^{-x}x, x>=ρ|z||ε| -> 1/λ<=|ε|/(…)
            t=ts[0]; # small x: B1>=C0 e^{-0.5} x (x<=0.5); otherwise gmin(0.5,...)
            w=max(w, 1/max(1e-300,(2*(C0*np.exp(-.5)*rho*2/t-bmax/2))), t*t/(2*(gmin(.5,2.)-bmax*t*t/2)))
        out.append(w)
    # n>Lmax: the bound is monotone in n (x and |z| increase), so the last n suffices
    return np.array(out)
def check(e0,de,h0,dh,N,L,rho,exp=True,x0=None,verbose=False):
    """rho: the region is Re(1/ε)>=rho. Returns (ok, rmin, rmax, info)"""
    M=L+3*N; assert L>=2*N
    # approximate solution: quadratic polynomial in ε, h, coefficients from differences
    xs={}; x=x0
    x,ok=newton(e0,h0,x,N,exp)
    if not ok: return False,0,0,None
    s=0.5*de; t=0.5*dh; X=lambda a,b:newton(e0+a*s,h0+b*t,x,N,exp)
    pts={}
    for a,b in [(1,0),(-1,0),(0,1),(0,-1),(1,1),(-1,-1)]:
        y,ok=X(a,b)
        if not ok: return False,0,0,None
        pts[a,b]=y
    # degree 2: u=(ε-ε0)/de, v=(h-h0)/dh
    p10=(pts[1,0]-pts[-1,0])/(2*.5); p01=(pts[0,1]-pts[0,-1])/(2*.5)
    p20=(pts[1,0]+pts[-1,0]-2*x)/(2*.25); p02=(pts[0,1]+pts[0,-1]-2*x)/(2*.25)
    p11=((pts[1,1]+pts[-1,-1]-2*x)/2-.25*p20-.25*p02)/.25
    def xbar(u,v): return x+np.multiply.outer(u,p10)+np.multiply.outer(v,p01)+np.multiply.outer(u*u,p20)+np.multiply.outer(v*v,p02)+np.multiply.outer(u*v,p11)
    U=np.exp(2j*np.pi*np.arange(KE)/KE); V=np.exp(2j*np.pi*np.arange(KH)/KH)
    u=np.repeat(U,KH); v=np.tile(V,KE); e=e0+de*u; xb=xbar(u,v); h=h0+dh*v
    H=np.zeros((len(u),N+1),complex); H[:,1]=(np.exp(e) if exp else 1); H[:,2:]=xb[:,2:]
    r,J,al=FDF(e,xb[:,0],xb[:,1],H,h,None,N,L,M,exp)
    # row preconditioner p_n(ε): cubic Taylor polynomial of 1/λ̂_n (n=2..L); 1 for n=0,1
    _,_,sm,gm=mults(e0+de*0.5*np.exp(2j*np.pi*np.arange(16)/16),L,exp); bb=(x[1]+0.5*np.multiply.outer(np.exp(2j*np.pi*np.arange(16)/16),p10[1])+.25*np.exp(4j*np.pi*np.arange(16)/16)*p20[1])[:,None]
    lam=gm-2*bb*sm; lam[:,:2]=1; pc=np.fft.fft(1/lam,axis=0)/16; pc=pc[:4]/(0.5**np.arange(4))[:,None]
    p=sum(np.multiply.outer(u**k,pc[k]) for k in range(4))
    mid=lambda a:np.fft.fft2(a.reshape((KE,KH)+a.shape[1:]),axes=(0,1))/(KE*KH)
    Jf=J[:,:L+1,:]*p[:,:,None]; rf=r[:,:L+1]*p
    Jc=mid(Jf); A=np.linalg.inv(Jc[0,0]); Jn=np.einsum('ij,abjk->abik',A,Jc); Jn[0,0]-=np.eye(L+1)
    B=np.abs(Jn).sum((0,1)); Yv=np.abs(np.einsum('ij,abj->abi',A,mid(rf))).sum((0,1))
    Jt=np.abs(mid(J[:,L+1:,:])).sum((0,1)); Yt=np.abs(mid(r[:,L+1:])).sum((0,1))
    # columns j>L: α1 c_j+α2 d_j+α3 s_j = b1 + e^{-2jε} b2 + α3 s_j, b1=(α1+α2)/2, b2=(α1-α2)/2
    g3=[np.abs(mid(q)).sum((0,1)) for q in ((al[0]+al[1])/2,(al[0]-al[1])/2,al[2])]
    # aliasing and rounding: majorant on the circle of radius RR·de (absolute values only)
    eR=abs(e0)+RR*de; nn=np.arange(max(L,N)+1)
    if exp:
        xl=e0.real-RR*de; E=np.exp(-2*nn*xl); thR=np.exp(-nn*xl)
    else: thR=1.0
    cR=thR*np.cosh(nn*eR); mR=((1+E)/2,(1+E)/2,(np.minimum(thR*sinhc(nn*eR).real,(1+E)/2/np.maximum(nn*max(abs(e0)-RR*de,1e-9),1e-9))),2*nn**2*np.minimum(thR*Gfun(nn*eR).real,((1+E)/2)*(1+1/np.maximum(nn*max(abs(e0)-RR*de,1e-9),1e-9))/np.maximum(nn*max(abs(e0)-RR*de,1e-9),1e-9)**2)) if exp else (cR,cR,sinhc(nn*eR).real,2*nn**2*Gfun(nn*eR).real)
    mR=tuple(np.asarray(q,complex)[None,:] for q in mR)
    xa=np.abs(x)+RR*np.abs(p10)+np.abs(p01)+RR**2*np.abs(p20)+np.abs(p02)+RR*np.abs(p11)
    HR=np.zeros((1,N+1),complex); HR[0,1]=(np.exp(e0.real+RR*de) if exp else 1); HR[0,2:]=xa[2:]
    rR,JR,aR=FDF(np.array([eR],complex),xa[:1].astype(complex),xa[1:2].astype(complex),HR,np.array([h0+dh],complex),0,N,L,M,exp,True,mR)
    rR,JR=np.abs(rR[0]),np.abs(JR[0]); aR=sum(np.abs(q[0]) for q in aR); pR=sum(RR**k*np.abs(pc[k]) for k in range(4)); 
    al_=4*RR**(-KE)+1e-11; Aa=np.abs(A)
    B+=al_*(Aa@(JR[:L+1]*pR[:,None]))+1e-11; Yv+=al_*(Aa@(rR[:L+1]*pR)); Jt+=al_*JR[L+1:]; Yt+=al_*rR[L+1:]; g3=[q+al_*aR for q in g3]
    psup=np.abs(pc).sum(0)
    W=np.full(L+1,2.); W[0]=WK; W[1]=WB
    tlo=max(0,abs(e0)-de); thi=min(abs(e0)+de,1/rho); xlo=max(0,e0.real-de); bmax=float(sum(abs(q[1]) for q in (x,p10,p01,p20,p02,p11)))
    if thi<=tlo: return True,0,1e9,None
    mu=mus(L,M+2*N,tlo,thi,xlo,rho,bmax)   # n=L+1..M+2N, the last entry covers all later n
    mut=mu[:M-L]
    colA=(W[:,None]*Aa).sum(0)*psup         # r_n (n<=L) -> norm of the solution
    Y=(W*Yv).sum()+(2*mut*Yt).sum()
    Z=((W[:,None]*B).sum(0)+(2*mut[:,None]*Jt).sum(0))/W; Z=Z.max()
    # columns j>L
    cA=np.concatenate([colA,2*mu]); full=np.zeros(len(cA)+2*len(cA)+4*N+5)
    xj=(L+1)*max(xlo,rho*tlo*tlo); zj=(L+1)*tlo; ee=np.exp(-2*xj); sj=min(1,(1+ee)/2/zj) if zj>0 else 1
    a1=g3[0]+ee*g3[1]+sj*g3[2]; a1p=g3[1]+ee*g3[0]+sj*g3[2]; ce=2*N; zt=0
    for j in range(L+1,L+2*N+2):
        n=np.arange(len(cA)); im=n-j+ce; ip=n+j+ce
        v=np.where((im>=0)&(im<=4*N),a1[np.clip(im,0,4*N)],0)+np.where((ip>=0)&(ip<=4*N),a1p[np.clip(ip,0,4*N)],0)
        s_=(cA*v).sum()
        # also for θ=1 (central box) θ=e^{nε} is used for n>L, so |c_j|,|d_j|,|s_j|<=1
        zt=max(zt,s_/2)
    zt=max(zt,mu[1:].max()*max(a1.sum(),a1p.sum())); Zt=max(Z,zt)
    # second and higher order: polynomial in r with nonnegative coefficients
    nA=max(colA[0],colA[1:].max()/2,mu.max())
    mc=1.0 if exp else float(np.cosh(L*thi)); X=[np.abs(q) for q in (x,p10,p01,p20,p02,p11)]; xs_=sum(X); Hs=xs_.copy(); 
    H1=(np.exp(thi) if exp else 1); hm=h0+dh; nn=np.arange(N+1); Hv=np.concatenate([[0,H1],xs_[2:]])
    cs=2*mc*Hv.sum(); E2=thi**2
    def g(r):
        c=cs+mc*r; s=c; d=c; k=xs_[0]+r/WK; b=xs_[1]+r/WB; be=1+E2*b
        g1=hm*(c*c+d*d+4*be*s*c)+hm*hm*2*be*E2*s*(c*c+d*d)+k*(hm*hm*2*E2*c+hm**3*E2**2*(c*c+d*d))+2*b*s
        g0=c*c+d*d+4*be*s*c+hm*2*be*E2*s*(c*c+d*d)+k*hm*hm*E2**2*(c*c+d*d)
        return nA1*g1+colA[0]*g0
    nA1=max(colA[1:].max()/2,mu.max()); nA=1.0
    poly=np.polynomial.polynomial.Polynomial.fit(np.arange(7)*.1,[g(q) for q in np.arange(7)*.1],6,domain=[0,.6],window=[0,.6]).coef
    hi=lambda r:sum(poly[k]*r**k for k in range(2,7))*1.0001; dhi=lambda r:sum(k*poly[k]*r**(k-1) for k in range(2,7))*1.0001
    rs=np.geomspace(max(Y,1e-12),1,400); good=[q for q in rs if Y+Zt*q+nA*hi(q)<q and Zt+nA*dhi(q)<1]
    ok=len(good)>0
    if verbose: print(f'e0={e0:.4f} de={de} h0={h0:.4f} dh={dh} Y={Y:.2e} Z={Z:.3f} zt={zt:.3f} nA={nA:.3f} mu={mu.max():.4f} g2={poly[2]:.1f}',ok,good[:1],good[-1:])
    return ok,(good[0] if ok else 0),(good[-1] if ok else 0),dict(x=x,c=(p10,p01,p20,p02,p11),Y=Y,Z=Z,zt=zt,amp=cs*E2*hm)
def start(h0,N):      # at h=0: g_n=0 (n>=2), b=1/3, κ=6
    from explore import E2
    if h0<1e-9: return np.r_[6,1/3,np.zeros(N-1)].astype(complex)
    T=np.arcsinh(2/3/h0); n=np.arange(1,N+1); g=n*np.sinh(T)/np.sinh(n*T); return np.r_[6*np.sum(g**2),E2(T)/3,g[1:]].astype(complex)
