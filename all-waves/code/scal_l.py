"""Crude but true upper bounds of scalar quantities on the whole disc |z-z0|<=r (double precision plus a margin of 1%). Used for the aliasing in judge_l.py.
Movement of the roots: dy/dc0 = y/(1+c0²y²-c0). c0 and K=(c0-1)/μ² are power series in μ² with positive coefficients, so changes are bounded by real values."""
import numpy as np
S=1.01
def taylor(cf,x0,rho):                    # coefficients of δ^j in Σ cf_k T_k(x0+δ), times ρ^j
    p=len(cf)-1; t=[np.array([1.+0j]),np.array([x0,1.])]
    for k in range(2,p+1): q=np.zeros(k+1,complex); q[:k]+=2*x0*t[-1]; q[1:]+=2*t[-1]; q[:k-1]-=t[-2]; t.append(q)
    M=np.zeros((p+1,p+1),complex)
    for k,q in enumerate(t[:p+1]): M[:len(q),k]=q
    return M*(rho**np.arange(p+1))[:,None]
def tn(mu): return np.tan(mu)/mu if mu>1e-3 else 1+mu*mu/3
def Kf(x): return (np.tan(x)/x-1)/x**2 if x>.02 else 1/3+2*x*x/15+17*x**4/315+.01*x**4
def scal(s,z0,r,K1,ycen):
    a0=abs(z0); d=abs(1-z0*z0); t=(2*a0*r+r*r)/d; assert t<1; L=-np.log1p(-t); rx=4/s.um*r/(d*(1-t)); x0=4*np.arctanh(z0)/s.um-1
    Tm=taylor(s.cm,x0,rx); cm=Tm@s.cm; mc=abs(cm[0]); dm=abs(cm[1:]).sum()*S; assert dm<.5*mc
    sg=np.exp(s.ro*np.log(1-z0*z0)); sgu=abs(sg)*np.exp(s.ro*L)*S; mlo=mc-dm; rmax=a0+r; mu_=rmax*(mc+dm)*S; assert mu_<1.5
    o=dict(q=sgu/mlo,mB=(mc+dm)*S,rmax=rmax,gT=taylor(s.cg[:,0],x0,rx),AT=taylor(s.cA[:,0,0],x0,rx))
    muc=z0*cm[0]; dmu=(a0*dm+r*(mc+dm))*S; c0c=np.tan(muc)/muc if a0>1e-3 else 1+0j; dc=(tn(abs(muc)+dmu)-tn(abs(muc)))*S+1e-12; Kc=(c0c-1)/muc**2 if a0>1e-3 else 1/3; dK=(Kf(abs(muc)+dmu)-Kf(abs(muc)))*S+1e-9; assert dK<.8*abs(Kc)
    cu,cl=abs(c0c)+dc,abs(c0c)-dc; o['cu'],o['cl']=cu,cl; kp=c0c**2-Kc; dkp=2*abs(c0c)*dc+dc*dc+dK; assert dkp<abs(kp)
    o['dc'],o['c0c']=float(dc),c0c
    a=[cu**2*sgu/(mlo**2*(abs(kp)-dkp))*S]; b0lo=sg.real*1-abs(sg)*(np.exp(s.ro*L)-1)*S; be=[b0lo]; bs=[sgu]
    o['ms']=cu/(mlo**2*(abs(Kc)-dK))
    if K1:
        iv=sg/(cm[0]*z0); e1=np.exp(s.ro*L)/((1-dm/mc)*(1-r/a0))-1; y=ycen; ya=abs(y); dy=1.35*dc/(cl**2*ya); assert (dy<.1*ya).all() and ((cl*.9*ya)**2>5.7*(cu+1)).all()
        # movement of the roots: |dy/dc0| <= |y|/(|c0y|²-|c0-1|) <= 1.35/(cl²|y_c|) (while |y|>=.9|y_c|)
        yu,yl=ya+dy,ya-dy; a+=list(rmax*cu**2*yu/((cl*yl)**2-cu-1)*sgu/mlo*S); be+=list((y*iv).real-(ya*abs(iv)*e1+dy*abs(iv)*(1+e1))*S); bs+=list(yu*abs(iv)*(1+e1)*S)
        o['ivu']=abs(iv)*(1+e1)
    o['a'],o['be'],o['bs']=np.array(a),np.array(be),np.array(bs); return o
