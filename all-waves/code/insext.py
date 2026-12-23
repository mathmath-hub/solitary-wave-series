"""Checks all waves with σ<=e^{wc+h/2} at once. Base problem: disc |w-wc|<=dl, dl>=h/2. The problem in which k>=0 cells are inserted
in the uniform block [c-q,c+q] in the middle (w -> w-kh) is controlled by slightly inflated bounds of the base problem.
 Notation: rows i<=c with the left numbering, inserted rows (their twin is c), rows i>=c on the right. Differences occur only in columns more than q cells away."""
import sys,time,inspect,textwrap,numpy as np
import ball as Q, jr
from ball import *
def tailK(d): return (arb.pi()/4-jr.J1(arb(float(d)))).upper()                 # ∫_d^∞ K
class Ext:
    def __init__(x,s,f):
        d=np.load(f); x.c,x.q,x.b=int(d['c']),int(d['q']),int(d['b']); x.s=s; n=x.n=s.n; h=s.h; x.lo,x.hi=x.c-x.q,x.c+x.q+1
        # check of the construction: in the middle g is constant (independent of w), A is constant along diagonals, and entries beyond the width b that cross the middle are 0
        g,A=s.cg,s.cA; w=slice(x.lo,x.hi); assert (g[0,w]==g[0,x.c]).all() and (g[1:,w]==0).all(); I=np.arange(n)
        for e in range(-x.b,x.b+1): r=np.arange(max(x.lo,x.lo-e),min(x.hi,x.hi-e)); v_=A[0][r,r+e]; assert (v_==v_[0]).all()
        for e in range(-x.b,x.b+1):                                               # the same value also if only one of i, j lies in the middle
            r=np.arange(max(0,x.lo-x.b),min(n,x.hi+x.b)); r=r[((r>=x.lo)&(r<x.hi))|((r+e>=x.lo)&(r+e<x.hi))]; assert (A[0][r,r+e]==A[0][x.c,x.c+e]).all() and (A[1:][:,r,r+e]==0).all()
        far=np.abs(I[:,None]-I[None,:])>x.b; cr=(I[:,None]<=x.c)!=(I[None,:]<=x.c); assert (A[:,cr&far]==0).all(); m=(I>=x.lo)&(I<x.hi); assert (A[:,(m[:,None]|m[None,:])&far]==0).all()
        nd=np.array([float(t.mid()) for t in s.noda]); x.e=np.exp(nd[1:]-nd[x.c+1]); x.eq=np.exp(nd[x.lo+1]-nd[x.c+1])*np.exp(h)*(1+1e-9)
    def win(x,v):                                                                # replace the middle by its maximum (upper bound)
        y=up(v).copy(); y[x.lo:x.hi]=y[x.lo:x.hi].max(); return B(y)
    def sw(x,v,p):                                                               # replace by the maximum after removing the factor e^{pS}
        y=up(v).copy(); r=slice(x.lo,x.hi); y[r]=np.maximum(y[r],(y[r]*x.e[r]**(-p)).max()*x.e[r]**p*(1+1e-12)); return B(y)
    def eta(x,v):                                                                # bound for the sum over columns more than q cells to the left of c (rows i>=c only). Σ_{S_j<=S_lo} h e^{S_j}<=e^{S_lo+h}
        y=np.zeros(x.n); y[x.c:]=(up(v)/x.e).max()*x.eq*1.0001; return B(y)
    def cum(x,v,h): v=x.sw(v,1); return v.cumsum()*h+x.eta(v)
    def pre(x,v,h): v=x.sw(v,1); return (v.cumsum()-v)*h+x.eta(v)
    def inflate(x,o,c):
        s=x.s; h=s.h; hh=B(h); n=x.n; o=dict(o); I=np.arange(n)
        for k in ('p','P','dP'): o[k]=x.sw(B(up(o[k])*(1+1e-9)),1)
        for k in ('g','th','jump','sn','co','r0'): o[k]=x.win(o[k])
        o['iVi']=x.sw(o['iVi'],-1); o['b0']=x.sw(o['b0'],-1)
        gm=float(up(o['g']).max())+1/3+1e-12; tk=np.array([float(tailK((x.q+j)*h)) for j in range(max(x.c,n-1-x.c)+1)]); d1=tk[np.abs(I-x.c)]*gm*1.0001; d1[x.c]*=2; x.d1=d1        # the distance from row i to the columns with a difference is at least (q+|i-c|)h
        ch=B(Q.cosh(B(up(o['th'])+d1)).hi()); ds=ch*B(d1); p,P,iV=o['p'],o['P'],o['iVi']
        Vu=o['sg']*B(1.1)+3*c*x.cum(p*(o['sn']+ds+up(o['jump']@s.Kn)),h); r=slice(x.lo,x.hi); vm=float((up(Vu)[r]/x.e[r]).max())   # |V|/e^S (in the middle)
        R_=int(round(2.5/h)); lo,hi,cc=x.lo,x.hi,x.c; Tk=np.array([float(tailK(j*h)) for j in range(n+1)])
        # comparison with the right numbering: difference dR of θ in columns j>=lo; with the left numbering: difference dL in columns j<hi. On the right V also differs by the part left of lo (2vm e^{S_lo})
        dR=np.where(I>=lo,gm*Tk[np.clip(I-lo,0,n)],0.); dL=np.where(I<hi,gm*Tk[np.clip(hi-1-I,0,n)],0.); cR=(np.cumsum(up(p)*up(ch)*dR)*h*1.92+2*vm*x.eq)*(1+1e-9); cL=np.cumsum(up(p)*up(ch)*dL)*h*1.92*(1+1e-9)
        ex=np.zeros(n); ex[cc:]=cR[cc]*1.0001; dV=B((3*c*x.cum(p*ds,h)+B(ex)).hi()); den=1-dV*iV; assert (den.m-den.r>.5).all(); iV2=B((iV/den).hi()); dI=B((iV*iV2*dV).hi()); x.dV=dV
        sn,co=B((o['sn']+ds).hi()),B((o['co']+ds).hi()); db=B((c*P*(ds*iV2*iV2+2*sn*iV2*dI)).hi()); b0=B((o['b0']+db).hi()); da=B((c*P*(ds*iV2+co*dI)).hi()); de=B((3*c*P*ds).hi()); a0=B((c*P*co*iV2).hi()); e0=B((3*c*P*co).hi())
        o['r0']=x.win(o['r0']+c*P*(ds*iV2+sn*dI)); o['sn'],o['co'],o['iVi'],o['b0']=x.win(sn),x.win(co),x.sw(iV2,-1),x.sw(b0,-1)
        # far columns of the matrix
        AK=up(o['AK']); A=up(o['A']); x.Ar=A.sum(1)*(1+1e-12); dm=min(n-cc-x.b,cc-x.b)*h; at=x.Ar.max()*float(tailK(dm)); ja,jb=lo+R_,hi-R_
        fa_=np.where(I<=cc,AK[:,jb:].sum(1),0); fb=np.where(I>=cc,AK[:,:ja].sum(1),0); x.far=(fa_+fb+2*at)*(1+1e-12)
        Ot,Rt=up(s.O)[0],up(s.R)[0]; tl=2*h*np.exp(-(n-3)*h); x.tO=2*(Ot[x.q:].sum()+tl)*(1+1e-12); x.tR=2*(Rt[x.q:].sum()+tl)*1.1*(1+1e-12); x.tT=float(tailK((n-x.c)*h)); x.tL=float(tailK(x.c*h))
        z2=float((a0+b0*x.cum(e0,h)).max().hi()); mx=(up(e0)/x.e).max()
        ep=2e-6; assert np.exp(2*(float(s.noda[jb].mid())+s.kap*s.c0+s.c1))<ep/2 and np.exp(2*(float(s.noda[cc+1].mid())+s.kap*s.c0+s.c1))<1e-9   # deviation of P/e^S from 1
        def zz(d,cV,ok):                                                        # factor for the difference of the entries of 1-A(1-L) in the near columns
            dt=B(ch.hi()*d*ok); r=B(cV*ok)*iV+B(ep*ok); dn=1-r; assert (dn.m-dn.r>.3).all(); i2=B((iV/dn).hi()); dI=B((i2*r).hi()); a=c*P*(dt*i2+co*dI); b=c*P*(dt*i2*i2+2*sn*i2*dI); e=3*c*P*(dt+co*B(ep*ok))
            x.bz=b; return a+(b0+b)*((e.cumsum()-e/2)*h+e*h)+b*x.cum(e0,h)
        zR=zz(dR,cR,(I>=ja)*1.); x.bR=x.bz; zL=zz(dL,cL,(I<jb)*1.); le=np.where(I>=ja,mx*np.exp(h)*x.e[ja]*1.0001,0.); left,right=B((I<=cc)*1.),B((I>=cc)*1.)
        t1,t2,t3=(o['AK']@zL)*left,(o['AK']@zR)*right,2*(o['AK']@((b0+x.bR)*B(le)))*right; x.tx=B((t1+t2+t3+B(2*x.far*z2)).hi()); x.dbg=dict(zL=float(t1.max().hi()),zR=float(t2.max().hi()),le=float(t3.max().hi()),far=x.far.max(),Ar=float(x.Ar.max()),d1=float(d1.max()),dV=float((dV*iV).max().hi()),tO=x.tO,tR=x.tR,tx=float(x.tx.max().hi()),z2=z2,at=at); return o
    def wrap(x,push):
        def g(avg,sup_,T,L):
            avg,sup_=x.win(avg),x.win(sup_); y=push(avg,sup_,T,L); S=float(up(sup_).max()); a=float(up(avg).max()); return y[0]+B(S*x.tO+a*x.far+x.Ar*S*x.tR),y[1]+S*x.tT*1.0001,y[2]+S*x.tL*1.0001
        return g
def setup(s,x,o):
    import judge_r as J; src=textwrap.dedent(inspect.getsource(J.Reg.setup)); R=lambda a,b,k=1:(src.count(a)==k or (_ for _ in ()).throw(AssertionError((a,src.count(a))))) and src.replace(a,b)
    src=R('cum=lambda x:h*np.cumsum(x); pre=lambda x:h*(np.cumsum(x)-x)','cum=lambda x:EX.cum(x,h); pre=lambda x:EX.pre(x,h)'); src=R('Y=push(er,sr,gT,gL)','push=EX.wrap(push); Y=push(er,sr,gT,gL)'); src=R('uc,uT,uL=u;','uc,uT,uL=u; uc=EX.win(uc);'); src=R('Y[0]+y[0]+X@uc','Y[0]+y[0]+X@uc+EX.tx*float(up(uc).max())')
    src=src.replace('s.dbg=dict(','s.dbg=dict(dvE=float(dv[-1]),'); C=fa([jr.C2])[0]; ns=dict(np=jr.shim(),c=C,U=Q.U,EX=x,up=up); exec(src,ns); o2=x.inflate(o,C); return ns['setup'](s,o2)+(o2,)
if __name__=='__main__':
    t0=time.time(); f=sys.argv[1]; d=np.load(f); wc,dl=float(d['c0']),float(d['c1']); s=jr.Reg(f); h=s.h; assert dl>=h/2*(1+1e-6); x=Ext(s,f); print('Reg n',s.n,'%.0fs'%(time.time()-t0),flush=True)
    o=s.disc(complex(wc),dl,10,1.6*dl,8*dl); print('disc %.0fs'%(time.time()-t0),flush=True); Y,G,o2=setup(s,x,o); print({k:float('%.3g'%v) for k,v in x.dbg.items()},flush=True); n=s.n
    u=tuple(up(y) for y in Y); u=(up(x.win(u[0])),u[1],u[2])
    for it in range(80):
        v_=G(tuple(B(y) for y in u)); assert v_ is not None,'diverged'; u2=tuple(up(y) for y in v_); u2=(up(x.win(u2[0])),u2[1],u2[2]); dd=max(np.max(abs(a-b)) for a,b in zip(u,u2)); u=u2; assert u[0].max()<1,'diverged'
        if dd<1e-8: break
    U=tuple(a*1.02+1e-9 for a in u); y=G(tuple(B(a) for a in U)); lam=float(max((up(a)/b).max() for a,b in zip(y,U)))*(1+1e-12); print('iterations',it,'max u',u[0].max(),'T',u[1],'L',u[2],'check λ=',lam,'pass' if lam<1 else 'FAIL',flush=True)
    # upper bound of F² (real w): V_P(end) + variation on the disc + change by the insertion + oscillation in the cells + ball + right tail
    c=fa([jr.C2])[0]; w=acb(wc); K=arb(s.kap)
    nd=[(a+K*wc).exp().asinh() for a in s.noda]; P=fa([(b-a)/s.ha for a,b in zip(nd,nd[1:])]); T=[t.real for t in s.Ta(w,s.pg)]; th=(fa(T).reshape(1,-1)@s.cth)[0]; f_=P*Q.sin(th); VP=fa([arb(wc).exp()])[0]+3*c*(f_.sum()*h)
    thU=B(up(o2['th'])+up(o2['jump']@s.Kn)+x.d1+U[0]); fr=3*c*x.cum(o2['p']*Q.cosh(thU)*B(U[0]),h)[-1]; tT=float((o2['g'][::-1]*s.Ke).sum().hi())+x.d1[-1]; Rt=3*c*o['pT']*Q.sinh(B(tT+U[1]))/s.g
    F2=VP+o['dVend']+B(up(x.dV)[-1])+B(s.dbg['dvE'])+fr+Rt; print('V_P',float(VP.m),'disc',float(o['dVend'].hi()),'insertion',up(x.dV)[-1],'oscillation',s.dbg['dvE'],'ball',float(fr.hi()),'tail',float(Rt.hi())); F=float(np.sqrt(F2.hi())*(1+1e-15)); print('for all waves with σ<=exp(%.4f): F<=%.7f'%(wc+h/2,F),'%.0fs'%(time.time()-t0))
    tm=(th.m-th.r)-up(o['jump']@s.Kn); print('lower bound of max θ_P',tm.max()-.02,'ball',U[0].max())
