"""Accurate solutions at real w_k. N_f=Σ g_j G(S-x_j) (Gaussians), θ_f=K*N_f, V_f=σexp(3∫N_f). Upper bound for the residual N_f-cP sinθ_f/V_f on the whole line, with ball."""
import sys,os,pickle,numpy as np
sys.path.insert(1,'fine')
from ball import *
import ball as Q
import importlib.util
ctx.prec=100
H=arb(2)/25; h=.08; JA,JB=-500,700; n=JB-JA+1; Qg=H*17/10; PIa=arb.pi(); C=2/PIa; NRM=Qg*(2*PIa).sqrt()
_s=importlib.util.spec_from_file_location('fbase','fine/base.py'); _b=importlib.util.module_from_spec(_s); _s.loader.exec_module(_b); KG,EG,GG,Pf=_b.KG,_b.EG,_b.GG,_b.Pf; ctx.prec=100
ML=28; DEL=.2; cl=[(1+(PIa*(2*l+1)/(2*ML)).cos())/2 for l in range(ML)]; rho=(DEL/(h/2))+np.sqrt((DEL/(h/2))**2+1); XR=h/2*(rho+1/rho)/2; LAM=2/np.pi*np.log(ML)+1.001; BL=np.exp(DEL**2/2/(1.7*h)**2)*1.0001
xg=[H*j for j in range(JA,JB+1)]; ix=np.arange(n); DD=ix[:,None]-ix[None,:]+n-1
def tab():
    f='fineb_tab.pkl'
    if not os.path.exists(f):
        T=[]
        for l in range(-1,ML):
            o=H*cl[l] if l>=0 else arb(0); T.append([(lambda b:(b.m,np.array(b.r)))(fa([F(H*m+o) for m in range(-(n-1),n)])) for F in (KG,EG,GG)])
        P=[(lambda b:(b.m,np.array(b.r)))(fa([Pf(x+(H*cl[l] if l>=0 else 0)) for x in xg])) for l in range(-1,ML)]; pickle.dump((T,P),open(f+'.%d'%os.getpid(),'wb')); os.rename(f+'.%d'%os.getpid(),f)
    T,P=pickle.load(open(f,'rb')); return [[B(*t) for t in L] for L in T],[B(*p) for p in P]
TT,PP=tab(); Kd,Ed,Gd=[t.m[DD] for t in TT[0]]; Pd=PP[0].m; cf=float(C.mid())
cG=np.array([np.exp(-(max(abs(m*h+h/2)-XR,0)/(1.7*h))**2/2) for m in range(-(n-1),n)])*1.0001; _kg=np.array([float(KG(H*m/4).mid()) for m in range(0,4*n+8)]); cK=np.array([_kg[int(max(abs(m*h+h/2)-XR,0)/(h/4))]*1.0001+1e-28 for m in range(-(n-1),n)])
def newton(w,g):                                                                # double precision (candidate)
    for it in range(15):
        th=Kd@g; V=np.exp(w+3*(Ed@g)); f0=cf*Pd*np.sin(th)/V; d=np.linalg.solve(Gd-(cf*Pd*np.cos(th)/V)[:,None]*Kd+3*f0[:,None]*Ed,Gd@g-f0); g=g-d; e=abs(Gd@d).max()
        if e<3e-15: break
    assert np.isfinite(g).all() and e<1e-9,(w,e); return g
def resid(ws,g):
    """ws: list of (real) Arb numbers, g: (n,K) double precision. -> for each cell [x_i,x_i+h] an upper bound of |residual| (n,K), the range of V, samples of θ"""
    K=g.shape[1]; W=fa(ws).reshape(1,K); R=np.zeros((n,K)); TH=[]; Vlo=None; Gm=B(g); c=fa([C])[0]
    for l in range(1,ML+1):
        K_,E_,G_=[B(t.m[DD],t.r[DD]) for t in TT[l]]; a,b,d=K_@Gm,E_@Gm,G_@Gm; V=vexp(W+3*b); r=d-c*PP[l].reshape(n,1)*vsin(a)/V; R=np.maximum(R,up(abs(r))); TH.append(a.m); lo,hi=V.lo(),V.hi(); Vlo=lo if Vlo is None else np.minimum(Vlo,lo); Vhi=hi if l==1 else np.maximum(Vhi,hi)
    ag=np.abs(g); Nt=BL*(cG[DD]@ag)*1.001; tt=BL*(cK[DD]@ag)*1.001; x=np.arange(JA,JB+1)*h; Pt=np.minimum(1,np.exp(x+h/2+XR)*1.001)
    iV=1/Vlo*np.exp(3*Nt*(DEL+2*h)); M=Nt+cf*Pt[:,None]*np.sinh(tt)*iV*1.001; terr=4*M*rho**-(ML-1)/(rho-1)*1.01; return LAM*R+terr,Vlo,Vhi,Nt,tt,np.array(TH)
def F2(w,g): return (w+3*sum((arb(float(v)) for v in g),arb(0))*NRM).exp()
if __name__=='__main__':
    import time; t0=time.time(); g0=np.load('fine/start.npy'); J0=-562; g=g0[JA-J0:JA-J0+n]; ws=[arb('-3.985'),arb('-4.1')]; G=[]
    for w in ws: g=newton(float(w.mid()),g); G.append(g)
    print('Newton %.1fs'%(time.time()-t0)); G=np.array(G).T; R,Vl,Vh,Nt,tt,TH=resid(ws,G); print('residual',R.max(0),'Σ|g|',abs(G).sum(0),'%.1fs'%(time.time()-t0)); print([F2(w,G[:,k]).sqrt().str(20) for k,w in enumerate(ws)],R[-3:,0],R[:3,0])
