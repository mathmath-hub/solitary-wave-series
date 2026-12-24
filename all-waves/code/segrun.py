"""Upper bound of F on real intervals [wc-HW,wc+HW] (w=log σ). python3 segrun.py k K [number of nodes]
 1. On the disc |w-wc|<=DL we check that the ball U is mapped into λU (so the solution is analytic on the disc, and a solitary wave for real w).
 2. At the Chebyshev nodes w_k the residual of the accurate solution θ_f is bounded, and F²(w_k) is enclosed by the Schwarz-Pick lemma.
 3. The interpolation error follows from a bound M of F²-constant on the disc and the size ρ of the ellipse; this bounds the maximum of F² on the interval."""
import sys,time,json,os,numpy as np
from ball import *
import ball as Q, jr, seg, fineb as FB
DL=.17
# list of intervals (0 to 4 are not used): 19 for [-3.885,-1.27] and 37 for [-9.25,-4.085]. [-4.085,-3.885] in between is treated by the computation of the maximum (finv.py)
SEG=[None]*5+[(-1.34,.07),(-1.475,.07)]+[(-.58-(2*i+1)*3.305/48,3.305/48) for i in range(7,24)]+[(-4.085-(2*i+1)*5.165/74,5.165/74) for i in range(37)]
C2=fa([jr.C2])[0]; UPF=1+1e-12
def frame(s,G,Y,fac=2.5,FL=.1):
    n=s.n; u=tuple(up(y) for y in Y)
    for _ in range(80):
        v_=G(tuple(B(x) for x in u)); assert v_ is not None,'diverged'; u2=tuple(up(y) for y in v_); assert u2[0].max()<1,'diverged'; d=max(np.max(abs(a-b)) for a,b in zip(u,u2)); u=u2
        if d<1e-7: break
    best=None
    for f in (fac,1.8,1.4):
        top=f*u[0].max(); U=(u[0]*0+top,top,top); bad=False
        for it in range(8):
            y=G(tuple(B(x) for x in U))
            if y is None: bad=True; break
            y=tuple(up(a) for a in y); k=top/y[0].max(); U=tuple(np.maximum(a*k,FL*top) for a in y)
        if bad: continue
        y=G(tuple(B(x) for x in U))
        if y is None: continue
        lam=float(max((up(y[0])/U[0]).max(),up(y[1])/U[1],up(y[2])/U[2]))*UPF
        if lam<.98 and (best is None or lam<best[0]): best=(lam,U,f)
        if lam<.9: break
    assert best,'ball'; return best
def one(i,kn=None,wc=None,dl=DL,hw=.07,verb=False):
    t0=time.time(); wc,hw=SEG[i] if wc is None else (wc,hw); hw=hw*(1+1e-9); kn=kn or (10 if -4.5<wc<-3.4 else 7); F_='/tmp/sg_%d.npz'%os.getpid(); n0=FB.n
    # start: continuation of the accurate solution
    g=start(wc); xg=np.arange(FB.JA,FB.JB+1)*FB.h; th=FB.Kd@g; _,_,eg,eA,_=seg.build(wc,dl,F_,(xg,th)); s=jr.Reg(F_); o=s.disc(complex(wc),dl,48,1.2*dl,2.4*dl); Y,G=s.setup(o); os.remove(F_); lam,U,f=frame(s,G,Y); n=s.n; h=s.h; gam=s.g; t1=time.time()-t0
    p,pT=o['p'],o['pT']; ha=arb(h); kap=arb(s.kap); WC=arb(wc); hh=B(h)
    push=lambda sup_,avg_,T,L:(lambda t:((s.O@sup_+o['AK']@avg_+o['A']@(s.R@sup_+t)+t),(sup_[::-1]*s.Ke).sum()+T*s.tm+L*s.colL[-1],(sup_*s.Ke).sum()+2*L*Q.PI/4+T*s.colT[0]))(s.colT*T+s.colL*L)
    th_=up(o['th'])+up(o['jump']@s.Kn)+U[0]; dVU=3*C2*((p*Q.cosh(B(th_))*B(U[0])).sum()*hh+pT*Q.cosh(B(U[1]+.01))*B(U[1])/gam+o['eL']*Q.cosh(B(U[2]+.01))*B(U[2]))          # variation of V(∞) in the ball
    # variation of F² on the disc: V_P(end)-V_P(wc), the right tail, and the ball
    assert s.dbg['tT']<.0099 and float((o['g']*s.Ke).sum().hi())<.0099        # the +.01 below is sufficient
    M=float((o['dVend']+dVU+B(s.dbg['dvE'])+3*C2*pT*Q.sinh(B(float(s.dbg['tT'])*1.0001)))); 
    ws=[WC+arb(hw)*(FB.PIa*(2*j+1)/(2*kn)).cos() for j in range(kn)]; gs=[]; q=g
    for w in ws: q=FB.newton(float(w.mid()),q); gs.append(q)
    gs=np.array(gs).T; R,Vl,Vh,Nt,tt,TH=FB.resid(ws,gs); vals=[]; er_=[]; ss=[]; xg=np.arange(FB.JA,FB.JB+1)*FB.h; hf=FB.h; sg2=1.7*hf
    for k,w in enumerate(ws):
        w_=float(w.mid()); r=R[:,k].copy(); nd=s.nod_=np.array([float(x.mid()) for x in s.noda]); sj=xg-s.kap*w_; gk=gs[:,k]; ag=abs(gk)
        # correction for using V made from θ_f instead of V_f (integral of the residual)
        dVc=3*hf*np.cumsum(r*Vh[:,k])*1.001; r=(r+cf_(xg)*np.minimum(1,2*tt[:,k])/Vl[:,k]**2*dVc*1.01)*(1+1e-9); dV=dVc[-1]
        nR=n; lo=np.searchsorted(sj+hf,nd[:-1]-1e-9); hi=np.searchsorted(sj,nd[1:]+1e-9); Rj=np.array([r[a:b].max() for a,b in zip(lo,hi)]); assert (hi>lo).all()
        qq=sj+hf>nd[-1]; T=(r[qq]*np.exp(gam*(sj[qq]+hf-nd[-1]))).max(); L=r[sj<nd[0]].max()
        # outside the fine grid (right): N_f is a tail of Gaussians, θ_f a tail of the kernel, at most e^{-(S-x_j)}
        e=xg[-1]+hf; NR=float(FB.NRM.mid())*1.4; KGb=lambda d:np.minimum(1.6,NR*np.exp(-np.maximum(d-.3,0))*2); tR=(ag*KGb(e-xg)).sum(); Nf=(ag*np.exp(-(np.maximum(e-xg,0)/sg2)**2/2)).sum(); T=max(T,(Nf+cf0*tR*1.2/Vl[-1,k])*np.exp(gam*(e-s.kap*w_-nd[-1]))*1.001)
        tl=(ag*KGb(xg-xg[0])).sum(); L=max(L,(ag*np.exp(-(np.maximum(xg-xg[0],0)/sg2)**2/2)).sum()+cf0*np.exp(xg[0])*tl*1.2/Vl[:,k].min())
        y=push(B(Rj),B(Rj),B(T),B(L)); rn=float(max((up(y[0])/U[0]).max(),up(y[1])/U[1],up(y[2])/U[2]))*UPF
        # θ_f-θ_P=K*(N_f-g_P) lies in sU. Cell averages of N_f (closed form) and their oscillation
        gP=(fa(s.Ta(w,s.pg)).reshape(1,-1)@B(s.cg))[0].real; nda=[x+kap*w for x in s.noda]; ndf=np.array([float(x.mid()) for x in nda]); av,osc=cellN(ndf,h,gk,ag); dav=av-gP; sup_=up(abs(dav))+osc
        # N_f outside the grid of the check: coefficients of the tails
        # right: N_f<=θ_f/V+residual, with θ_f bounded by the largest sample (28 points in each cell, plus the slope)
        Mx=lambda a:a; Nr=(up(abs(Nsamp(gk,ndf[-1],e)[0])),Nsamp(gk,ndf[-1],e)[1]); Tn=(Nr[0]*np.exp(gam*(Nr[1]-ndf[-1]))).max()*1.001; Tn=max(Tn,T); Ln_=Nsamp(gk,xg[0],ndf[0]); Ln=max((up(abs(Ln_[0]))).max(),L)
        y2=(s.O@B(sup_)+abs_mv(s.Kb,dav)+B(s.colT*B(Tn)+s.colL*B(Ln)).__add__(0) if False else s.O@B(sup_)+absv(s.Kb@dav)+s.colT*B(Tn)+s.colL*B(Ln)); yT=(B(sup_)[::-1]*s.Ke).sum()+B(Tn)*s.tm+B(Ln)*s.colL[-1]; yL=(B(sup_)*s.Ke).sum()+2*B(Ln)*Q.PI/4+B(Tn)*s.colT[0]
        sv=float(max((up(y2)/U[0]).max(),up(yT)/U[1],up(yL)/U[2]))*UPF; assert sv<.999,'outside the ball %.3f'%sv
        er=rn*1.0001/((1-lam)*(1-sv**2)); dF=float(3*C2*((p*B(U[0])).sum()*hh+pT*B(U[1])/gam+o['eL']*B(U[2]))*B(er))*1.3+dV; er_.append(dF); ss.append(sv); vals.append(FB.F2(w,gk)+arb(0,dF))
    a=[2*sum((vals[j]*(FB.PIa*m*(2*j+1)/(2*kn)).cos() for j in range(kn)),arb(0))/kn for m in range(kn)]; a[0]=a[0]/2
    ra=dl/hw; rh=ra+np.sqrt(ra*ra-1); rh*=1-1e-12; ei=4*M*rh**-(kn-1)/(rh-1)*(1+1e-9)
    # maximum of the interpolating polynomial, enclosed on small subintervals
    N=200; mx=-9.;am=None
    for j in range(N):
        X=arb((2*j+1)/N-1,1.0000001/N); T=[arb(1),X]; [T.append(2*X*T[-1]-T[-2]) for _ in range(2,kn)]; mdl=arb((2*j+1)/N-1); Tm=[arb(1),mdl]; [Tm.append(2*mdl*Tm[-1]-Tm[-2]) for _ in range(2,kn)]; sl=sum((abs(a[m]).upper()*m*m for m in range(1,kn)),arb(0)); v_=float((sum((p_*q_ for p_,q_ in zip(a,Tm)),arb(0))+sl*arb(1.0000001/N)).upper())
        if v_>mx: mx,am=v_,float(mdl)
    Fh=float((arb(mx)+arb(ei)).sqrt().upper()); r=dict(i=i,wc=wc,hw=hw,dl=dl,lam=lam,umax=float(U[0].max()),s=max(ss),errF2=float(max(er_)),M=M,interp=float(ei),Fh=Fh*(1+1e-15),Fend=[float(v.sqrt().mid()) for v in (vals[0],vals[-1])],ok=True,t=round(time.time()-t0),tb=round(t1),eg=float(eg),eA=float(eA)); return r
cf0=2/np.pi; cf_=lambda x:cf0*np.minimum(1,np.exp(x+FB.h)*1.001)
def absv(x): return B(up(abs(x)))
_erf=None
def cellN(ndf,h,g,ag):
    """Cell averages of N_f (enclosures) and bounds for the oscillation around them. ndf: positions of the nodes (their rounding 1e-14 is added to the oscillation)"""
    q=1.7*FB.h; xg=np.arange(FB.JA,FB.JB+1)*FB.h; m=(ndf[1:]+ndf[:-1])/2; D=m[:,None]-xg[None,:]; Z=B(D)/fa([FB.Qg])[0]; keep=np.abs(D)<14*q
    E=B(np.zeros_like(D)); idx=np.nonzero(keep); z=Z[idx]; e=vexp2(-(z*z)/2); e0=np.zeros_like(D); e1=np.zeros_like(D); e0[idx]=e.m; e1[idx]=e.r; E=B(e0,e1)
    N0=E@B(g); a=np.abs(D)/q; aD=np.maximum(np.abs(D)-h,0)/q; bd=np.exp(-aD**2/2)
    # bounds of N' and N'' (anywhere in the cell). Average = N0+h²/24 N'' (bounded with |N''|)
    N1=abs((B(-D/q/q)*E)@B(g)); s2=(bd*(1+(a+h/q)**2)/q/q)@ag*1.001; dN=up(N1)+h/2*s2; return B(N0.m,N0.r+(h*h/24*s2+1e-13*dN+1e-30)*1.001),(h/2*dN+h*h/24*s2+1e-13*dN)*1.001
def Nsamp(g,a,b):
    """Cuts [a,b] finely; bounds of |N_f| on each subinterval, and the right ends"""
    if b<=a: return B(np.zeros(1)),np.array([a])
    q=1.7*FB.h; xg=np.arange(FB.JA,FB.JB+1)*FB.h; e=np.linspace(a,b,max(2,int((b-a)/.02)+2)); m=(e[1:]+e[:-1])/2; w=e[1]-e[0]; D=m[:,None]-xg[None,:]; Z=B(D)/fa([FB.Qg])[0]; keep=np.abs(D)<14*q; idx=np.nonzero(keep); z=Z[idx]; x=vexp2(-(z*z)/2); e0=np.zeros_like(D);e1=np.zeros_like(D);e0[idx]=x.m;e1[idx]=x.r; N0=B(e0,e1)@B(g); a_=np.abs(D)/q; N1=((np.exp(-(np.maximum(np.abs(D)-w,0)/q)**2/2)*(a_+w/q))/q)@np.abs(g)*1.001 if False else None
    N1=up(abs((B(-D/q/q)*B(e0,e1))@B(g))); s2=(np.exp(-(np.maximum(np.abs(D)-w,0)/q)**2/2)*(1+(a_+w/q)**2)/q/q)@np.abs(g)*1.001; return B(up(abs(N0))+w/2*(N1+w/2*s2)*1.001),e[1:]
def vexp2(x): return vexp(x)
_st={}
def start(wc):
    """Continues the accurate solution from w=-3.985 (intermediate results are kept)"""
    if not _st: g0=np.load('fine/start.npy'); _st[-3.985]=g0[FB.JA+562:FB.JA+562+FB.n]
    w=min(_st,key=lambda x:abs(x-wc)); g=_st[w]
    while abs(w-wc)>1e-12: w+=np.clip(wc-w,-.1,.1); g=FB.newton(w,g); _st[w]=g
    return g
if __name__=='__main__':
    if sys.argv[1]=='t': print(one(0,int(sys.argv[3]) if len(sys.argv)>3 else None,float(sys.argv[2]))); sys.exit()
    k,K=int(sys.argv[1]),int(sys.argv[2]); N=len(SEG); done={json.loads(l)['i'] for l in open('seg.jsonl')} if os.path.exists('seg.jsonl') else set()
    for i in range(5+k,N,K):
        if i in done: continue
        try: r=one(i)
        except AssertionError as e: r=dict(i=i,ok=False,why=str(e))
        print(r,flush=True); open('seg.jsonl','a').write(json.dumps(r)+'\n')
