"""Maximum of F on I=[-4.085,-3.885] (w=log σ). The residuals come from fine/resid.py (Arb), the ball and the conversion of errors use ball (interval arithmetic), interpolation and maximum use Arb."""
import sys,pickle,json,time,numpy as np
from ball import *
import ball as Q, jr, fineb as FB, segrun as S
FD='fine/'; NC=26; PIa=arb.pi(); WC,WH=arb('-3.985'),arb('0.1'); wa=[WC+WH*(PIa*(2*j+1)/(2*NC)).cos() for j in range(NC)]; t0=time.time()
FB.JA,FB.JB,FB.n=-562,1200,1763; hf=FB.h; sg2=1.7*hf; xg=np.arange(FB.JA,FB.JB+1)*hf; cf0=S.cf0
G_=[[arb(x) for x in pickle.load(open(FD+'g_%02d.pkl'%j,'rb'))] for j in range(NC)]
EGt=fa([FB.EG(FB.H*m) for m in range(-(FB.n-1),FB.n)]); ix=np.arange(FB.n); DD=ix[:,None]-ix[None,:]+FB.n-1; EGm=B(EGt.m[DD],EGt.r[DD])
s=jr.Reg('regR_e.npz'); dl=.1001; o=s.disc(complex(-3.985),dl,32); Y,G=s.setup(o); lam,U,f=S.frame(s,G,Y); n=s.n; h=s.h; gam=s.g; hh=B(h); C2=S.C2; UPF=S.UPF; print('ball λ=%.6f max %.5f'%(lam,U[0].max()),'%.0fs'%(time.time()-t0),flush=True)
p,pT=o['p'],o['pT']; push=lambda sup_,avg_,T,L:(lambda t:((s.O@sup_+o['AK']@avg_+o['A']@(s.R@sup_+t)+t),(sup_[::-1]*s.Ke).sum()+T*s.tm+L*s.colL[-1],(sup_*s.Ke).sum()+2*L*Q.PI/4+T*s.colT[0]))(s.colT*T+s.colL*L)
errs=[]; vals=[]; ss=[]
for j,w in enumerate(wa):
    w_=float(w.mid()); d=np.load(FD+'rb_%02d.npz'%j); gb=fa(G_[j]); gk=gb.m; ag=(np.abs(gk)+gb.r)*(1+1e-15); assert gb.r.max()<1e-17 or gb.r.max()<1e-15
    r=d['r']*1.001; Nt,tt=d['Nt']*1.001,d['tt']*1.001; assert abs(d['x']-xg).max()<1e-12
    Vn=vexp(fa([w])[0]+3*(EGm@gb)); eh=np.exp(3*Nt*hf)*1.0001; Vl=Vn.lo()/eh; Vh=Vn.hi()*eh                    # V_f on the cell [x_i,x_i+h] ((ln V)'=3N_f, |N_f|<=Nt)
    dVc=3*hf*np.cumsum(r*Vh)*1.001; r=(r+S.cf_(xg)*np.minimum(1,2*tt)/Vl**2*dVc*1.01)*(1+1e-9); dV=dVc[-1]
    sj=xg-s.kap*w_; nd=np.array([float(x.mid()) for x in s.noda]); lo=np.searchsorted(sj+hf,nd[:-1]-1e-9); hi=np.searchsorted(sj,nd[1:]+1e-9); assert (hi>lo).all(); Rj=np.array([r[a:b].max() for a,b in zip(lo,hi)])
    qq=sj+hf>nd[-1]; T=(r[qq]*np.exp(gam*(sj[qq]+hf-nd[-1]))).max()*1.0001; L=r[sj<nd[0]].max(); e=xg[-1]+hf; NR=float(FB.NRM.mid())*1.4; KGb=lambda d:np.minimum(1.6,NR*np.exp(-np.maximum(d-.3,0))*2)
    tR=(ag*KGb(e-xg)).sum(); Nf=(ag*np.exp(-(np.maximum(e-xg,0)/sg2)**2/2)).sum(); T=max(T,(Nf+cf0*tR*1.2/Vl[-1])*np.exp(gam*(e-s.kap*w_-nd[-1]))*1.001); tl=(ag*KGb(xg-xg[0])).sum(); L=max(L,(ag*np.exp(-(np.maximum(xg-xg[0],0)/sg2)**2/2)).sum()+cf0*np.exp(xg[0])*tl*1.2/Vl.min())
    y=push(B(Rj),B(Rj),B(T),B(L)); rn=float(max((up(y[0])/U[0]).max(),up(y[1])/U[1],up(y[2])/U[2]))*UPF
    gP=(fa(s.Ta(acb(w),s.pg)).reshape(1,-1)@B(s.cg))[0].real; ndf=np.array([float((x+arb(s.kap)*w).mid()) for x in s.noda]); av,osc=S.cellN(ndf,h,gk,ag); av=B(av.m,av.r+gb.r.sum()*1.01); osc=osc+2*gb.r.sum()*1.01; dav=av-gP; sup_=up(abs(dav))+osc
    Nr=S.Nsamp(gk,ndf[-1],e); Tn=max((up(abs(Nr[0]))*np.exp(gam*(Nr[1]-ndf[-1]))).max()*1.001,T)+gb.r.sum()*np.exp(gam*(e-ndf[-1])); Ln=max(up(abs(S.Nsamp(gk,xg[0],ndf[0])[0])).max(),L)+gb.r.sum()
    y2=s.O@B(sup_)+S.absv(s.Kb@dav)+s.colT*B(Tn)+s.colL*B(Ln); yT=(B(sup_)[::-1]*s.Ke).sum()+B(Tn)*s.tm+B(Ln)*s.colL[-1]; yL=(B(sup_)*s.Ke).sum()+2*B(Ln)*Q.PI/4+B(Tn)*s.colT[0]; sv=float(max((up(y2)/U[0]).max(),up(yT)/U[1],up(yL)/U[2]))*UPF; assert sv<.999,sv
    er=rn*1.0001/((1-lam)*(1-sv**2)); dF=float(3*C2*((p*B(U[0])).sum()*hh+pT*B(U[1])/gam+o['eL']*B(U[2]))*B(er))*1.3+dV; errs.append(dF); ss.append(sv); vals.append((w+3*sum(G_[j],arb(0))*FB.NRM).exp()); print(j,'residual %.1e T %.1e L %.1e ‖ρ‖ %.2e s %.3f error of F² %.3e'%(r.max(),T,L,rn,sv,dF),flush=True)
# |F²| on the ellipse (foci at the ends of I, ρ=9). It is covered by small discs; only upper bounds of θ_P and P are used
ND=60; ctx.prec=100; mxB=0.; Dz=arb('0.995'); vR=np.load('discs_R.npz')['v']; vm=vR.max(0)*1.0001; ro=arb(9)
for k in range(ND):
    t=PIa*arb((2*k+1)/(2*ND),1.00001/(2*ND)); wz=acb(WC+WH*(ro+1/ro)/2*t.cos(),WH*(ro-1/ro)/2*t.sin()); 
    sub=8; 
    for q in range(sub):
        t=PIa*(arb(k)+arb((2*q+1)/(2*sub),1.00001/(2*sub)))/ND; wz=acb(WC+WH*(ro+1/ro)/2*t.cos(),WH*(ro-1/ro)/2*t.sin()); z=(1-wz.exp()).sqrt(); zz=z.real**2+z.imag**2; assert zz<Dz*z.real and wz.real<arb('-1.3'),'ellipse not inside the region'
    w0=complex(-3.985+.1*(9+1/9)/2*np.cos(np.pi*(k+.5)/ND),.1*(9-1/9)/2*np.sin(np.pi*(k+.5)/ND)); r_=.4556*np.pi/ND/2*1.02; W0=acb(w0.real,w0.imag); K=arb(s.kap); Tg=s.Tc(W0,s.pg); cg=B(s.cg); th=s.polysup(Tg,s.cth,r_); dg=np.diff(np.pad(s.cg,((0,0),(1,1))),axis=1); jump=s.polysup(Tg,B(dg,np.abs(dg)*2*Q.U),r_)
    P=[]
    for i in range(n):
        x=2*((s.noda[i]+s.noda[i+1])/2+K*W0); x=x+acb(arb(0,s.h+2*s.kap*r_),arb(0,2*s.kap*r_)); a=(-x).exp()+1; b=abs(a); P.append(arb(1) if False else 1/b.sqrt()) if b>0 else P.append(1/(abs(x.exp()+1)/abs(x.exp())).sqrt())
    P=B(fa(P).hi()); tb=up(th)+up(jump@s.Kn)+vm[:n]; y=(-2*(s.noda[-1]+K*(W0.real-r_))).exp(); pT_=1/(1-y).sqrt()
    # beyond the right end |θ_P|<=Σ|g_j|·h·K(distance to the end), beyond the left end |P|<=2e^{S'}
    tT=float(up(jump@s.Kn)[-1]+up(th)[-1])*2+vm[n]; b=float((abs(W0.exp())*arb(r_).exp()).upper()+(3*C2*((P*Q.sinh(B(tb))).sum()*hh)).hi())+float((3*arb(2)/PIa*pT_*arb(tT).sinh()/arb(gam)).upper())+.01
    assert np.isfinite(b); mxB=max(mxB,b)
print('on the ellipse |F²| <=',mxB)
a=[2*sum([vals[j]*(PIa*k*(2*j+1)/(2*NC)).cos() for j in range(NC)],arb(0))/NC for k in range(NC)]; a[0]=a[0]/2; e=max(errs); ip=4*mxB*9.**-(NC-1)/8*1.001; Lam=2/np.pi*np.log(NC)+1.001; tot=(ip+Lam*e)*1.0001
def TU(x):
    T=[arb(1),x]; D=[arb(0),arb(1)]
    for k in range(2,NC): T.append(2*x*T[-1]-T[-2]); D.append(2*T[-2]+2*x*D[-1]-D[-2])
    return sum([p*q for p,q in zip(a,T)],arb(0)),sum([p*q for p,q in zip(a,D)],arb(0))
lo,hi=arb('-.5'),arb('.5')
for _ in range(80):
    m=((lo+hi)/2).mid()
    if TU(m)[1]>0: lo=m
    else: hi=m
s2=sum([abs(a[k])*(k*k*(k*k-1))/3 for k in range(3,NC)],arb(0)); cc=4*a[2]+s2; assert cc<-arb('1e-4'),cc; v,dv=TU(m); up2=(v+abs(dv)**2*5000+arb(tot)).upper(); lo2=(v-arb(tot)).lower()
print('interpolation %.1e nodes %.2e'%(ip,Lam*e),'λ',lam,'s',max(ss)); print('F²  lower',arb(lo2).str(30,radius=False),'upper',arb(up2).str(30,radius=False)); print('F_max lower',arb(lo2).sqrt().lower().str(30,radius=False),'upper',arb(up2).sqrt().upper().str(30,radius=False),'%.0fs'%(time.time()-t0))
