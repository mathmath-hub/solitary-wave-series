"""Candidate (g and A) for the base problem of insext.py: w=wc (very small σ), |w-wc|<=dl, with g and A made uniform on a block of width 2q in the middle.
Usage: python3 ins.py wc q b dl (q, b as lengths in S). The result is only a candidate; insext.py checks everything it needs."""
import sys,os,time,numpy as np
import seg,jr,segrun as S
from ball import *
import ball as Q
h=seg.h; KAP=.9; SBX=float(__import__("os").environ.get("SBX","10.5"))
def cand(wc,qh,bh,f,dl,pg=3,pA=1,ns=5,rb=1.3):
    import fineb as FB; g=S.start(-9.); s0=dict(x=np.arange(FB.JA,FB.JB+1)*FB.h,th=FB.Kd@g)
    x,th=s0['x'],s0['th']                                                       # x is S'=S (without κ), solution for w=-9
    Sa=round((8.7-(1-KAP)*wc)/h)*h; Sb=round((SBX-KAP*wc)/h)*h; F=seg.Fl(Sa,int(round((Sa+Sb)/h))); m=(F.nod[1:]+F.nod[:-1])/2; X=m+KAP*wc     # the true S
    mid=-4.5; t0=np.where(X>wc/2,np.interp(np.maximum(X,mid),x,th),np.interp(np.minimum(X-(wc+9),mid),x,th)); n=F.n
    t,g,A,v=F.solve(wc,t0,True); print('n',n,'F',v**.5,'θ-π/6 in the middle',t[np.argmin(abs(X-wc/2))]-np.pi/6,flush=True)
    W=wc+rb*dl*np.exp(1j*np.pi*(np.arange(ns)+.5)/ns); G=[];As=[]
    for w in W: a,b,c_,_=F.solve(w,t+0j,True); G.append(b); As.append(c_)
    T=np.polynomial.chebyshev.chebvander((W-wc)/dl,max(pg,pA)); fit=lambda Y,p:(lambda Y,B_:np.linalg.lstsq(np.r_[B_.real,B_.imag],np.r_[Y.real,Y.imag],rcond=1e-12)[0])(np.array(Y).reshape(ns,-1),T[:,:p+1])
    cg=fit(G,pg); cA=fit(As,pA).reshape(pA+1,n,n); c=int(np.argmin(abs(X-wc/2))); q=int(round(qh/h)); b=int(round(bh/h))
    # make uniform: g=1/3; where i or j lies in [c-q,c+q], A is replaced by the average along the diagonal; entries with |i-j|>b that cross c are 0
    print('deviation of g (ends)',abs(cg[0][c-q:c+q+1]-1/3).max(),abs(cg[1:,c-q:c+q+1]).max()); cg[0][c-q:c+q+1]=1/3; cg[1:,c-q:c+q+1]=0
    i=np.arange(n); d=i[None,:]-i[:,None]; I,Jx=np.meshgrid(i,i,indexing='ij'); mid_=lambda k:(k>=c-q)&(k<=c+q); band=(mid_(I)|mid_(Jx)); cross=((I<=c)&(Jx>c))|((I>c)&(Jx<=c)); dg=np.zeros(2*n)
    for e in range(-b,b+1): r=np.arange(c-60,c+61); dg[e+n]=cA[0][r,r+e].mean()
    print('deviation of A',np.max([abs(cA[0][i_,i_+e]-dg[e+n]) for e in range(-b,b+1,7) for i_ in (c-q,c+q)]),'size at the edge',abs(dg[n+b]),abs(dg[n-b])); 
    M0=np.where(np.abs(d)<=b,dg[np.clip(d+n,0,2*n-1)],0.); cA[0][band]=M0[band]; cA[0][cross&(np.abs(d)>b)]=0; cA[1:][:,band|(cross&(np.abs(d)>b))]=0
    np.savez(f,cg=cg,cA=cA.astype(np.float32),c0=wc,c1=dl,arg=[wc,h,Sa,Sb,.2,KAP],c=c,q=q,b=b)
if __name__=='__main__':
    wc,qh,bh,dl=map(float,sys.argv[1:5]); t0=time.time(); f=os.environ.get('INSF','ins_base_new.npz'); cand(wc,qh,bh,f,dl); print('%.0fs'%(time.time()-t0),flush=True)
