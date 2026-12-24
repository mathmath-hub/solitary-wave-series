"""For an interval |w-wc|<=δ of the real axis (w=log σ, a complex disc) this makes the approximate solution θ_P and the approximate inverse A_P as polynomials in w; jr.py checks them. The construction may use ordinary precision (only candidates)."""
import sys,time,json,os,numpy as np
from ball import *
import jr
KAP=.9; c=2/np.pi; h=float(os.environ.get("SEGH","0.025"))
def j1f(x):
    from scipy.special import spence
    x=np.asarray(x,float); q=np.exp(-np.maximum(x,0)); return np.where(x>0,c*(np.pi**2/8-(spence(1-q)-spence(1-q*q)/4)),0.)
class Fl:                                                                        # discretisation in double precision (piecewise constant)
    def __init__(s,Sa,n):
        s.n=n; s.nod=-Sa+h*np.arange(n+1); from j12 import J2; j2=J2(h*np.arange(n+1)); kb=np.r_[2*j2[1],j2[2:]+j2[:-2]-2*j2[1:-1]]/h; i=np.arange(n); s.K=kb[np.abs(i[:,None]-i)]; s.Cm=h*(np.tril(np.ones((n,n)),-1)+.5*np.eye(n))
    def solve(s,w,th,A=False):
        n=s.n; P=np.diff(np.arcsinh(np.exp(s.nod+KAP*w)))/h; I=np.eye(n)
        for _ in range(40):
            V=np.exp(w)+3*c*(s.Cm@(P*np.sin(th))); g=c*P*np.sin(th)/V; r=th-s.K@g; L=s.K*(c*P*np.cos(th)/V)-(s.K*(g/V))@(s.Cm*(3*c*P*np.cos(th))); d=np.linalg.solve(I-L,-r); st=abs(d).max(); th=th+d*min(1,.5/st)
            if st<1e-12: break
        else: raise RuntimeError('no convergence')
        V=np.exp(w)+3*c*(s.Cm@(P*np.sin(th))); g=c*P*np.sin(th)/V; return th,g,(np.linalg.inv(I-L)-I if A else None),V[-1]
def build(wc,dl,f,th0=None,pg=9,pA=4,ns=9,rb=1.15):
    """th0=(grid of S', θ): start from a nearby solution"""
    Sa=round((8.7-(1-KAP)*wc)/h)*h; Sb=round(((10.5 if wc<-2 else 17.)-KAP*wc)/h)*h; F=Fl(Sa,int(round((Sa+Sb)/h))); m=(F.nod[1:]+F.nod[:-1])/2
    th,g,A,v=F.solve(wc,np.interp(m+KAP*wc,*th0)); W=wc+rb*dl*np.exp(1j*np.pi*(np.arange(ns)+.5)/ns); G=[];As=[]
    t0=t1=None
    for w in W:
        a=np.angle(w-wc)
        if t0 is None:
            t=th+0j
            for q in (.5,1): t,g,_,_=F.solve(wc+(w-wc)*q,t)
            t,g,A,_=F.solve(w,t,True)
        else: t,g,A,_=F.solve(w,t0 if t1 is None else 2*t0-t1,True)
        t1,t0=t0,t; G.append(g);As.append(A)
    x=(W-wc)/dl; T=np.polynomial.chebyshev.chebvander(x,max(pg,pA)); 
    def fit(Y,p): B_=T[:,:p+1]; Y=np.array(Y).reshape(ns,-1); C=np.linalg.lstsq(np.r_[B_.real,B_.imag],np.r_[Y.real,Y.imag],rcond=1e-12)[0]; return C,abs(B_@C-Y).max()
    cg,eg=fit(G,pg); cA,eA=fit(As,pA); n=F.n; cA=cA.reshape(pA+1,n,n).astype(np.float32); np.savez(f,cg=cg,cA=cA,c0=wc,c1=dl,arg=[wc,h,Sa,Sb,.2,KAP]); return (m+KAP*wc,th),v**.5,eg,eA,n
