"""Boundary of Δ_0.995, |z|>=0.235: enclosures of F² from the discs of the companion paper; Re 1/μ<1 and Re 1/√α<1/√0.4."""
import glob,pickle,sys,numpy as np
from flint import arb,acb,ctx
ctx.prec=100; D=arb('0.995'); pi=arb.pi(); dd=[]
for f in sorted(glob.glob('F2/F_*.pkl')):
    r=pickle.load(open(f,'rb')); assert r['ok']; side='L' if '_L_' in f else 'R'; m,e,t=r['CV']; dd.append((side,r['c'],r['dl'],[acb(arb(x.real,y),arb(x.imag,y)) for x,y in zip(m.tolist(),e.tolist())],t,r['dT']+r['DT'],int(f[-6:-4])))
print('discs',len(dd)); ball=lambda r:acb(arb(0,r),arb(0,r))
def isq(x): m=acb(x.real.mid(),x.imag.mid()); r=arb(float(abs(x-m).upper()))*(1+arb(2)**-50); assert x.real>0; return 1/m.sqrt()+ball(float((r/(abs(m)*(abs(m)-r).sqrt())).upper())*(1+1e-12)) if abs(m)>2*r else acb(arb(0,1e9),arb(0,1e9))
def F2(z,d):
    side,c,dl,C,t,E,_=d; u=(z if side=='L' else (1-z*z).log())-acb(c.real,c.imag)
    if not abs(u)<arb(dl): return None
    s=acb(0)
    for x in C[::-1]: s=s*u+x
    e=arb(t)+(arb(E)*(arb(abs(c)+dl)**2 if side=='L' else 1)); return s+ball(float(e.upper())*(1+1e-12))
def mu(F,z):
    f=complex(F); m=complex(z)*1.2247
    for _ in range(80): g=np.tan(m)/m; m=m-(g-f)/((1/np.cos(m)**2-g)/m)
    # Rouché for g(y)=sin y-F0 y cos y and sin y-F y cos y on |y-c|=ρ: |g'(c)|ρ-|g(c)|-ρ²/2 sup|g''| > |F-F0| sup|y cos y|
    c=acb(m.real,m.imag); F0=acb(F.real.mid(),F.imag.mid()); dF=abs(F-F0); g0=abs(c.sin()-F0*c*c.cos()); g1=abs(c.cos()*(1-F0)+F0*c*c.sin()); C1=abs(c.cos()); S1=abs(c.sin())
    a0=float((dF*abs(c)*C1/g1).abs_upper())+1e-12
    for r in (1.05,1.15,1.3,1.5,1.8,2.2,2.8):
        p=arb(a0*r); ch=p.cosh(); sh=p.sinh(); cs=C1*ch+S1*sh; sn=S1*ch+C1*sh; y=abs(c)+p                       # sup of |cos|,|sin| on the disc
        if g1*p-g0-p*p/2*(abs(2*F0-1)*sn+abs(F0)*y*cs)>dF*y*cs and abs(c.real)+p<pi: return c,p,F0
    return None
mm=[-9,-9]; bad=[]; T=[arb(1),1/arb('.4').sqrt()]; worst=[None,None]; miss=0; z0=.24
D_=.995; T0,T1=1.,float(T[1].lower()); mm=[-9.,-9.]; worst=[None,None]; cnt=0
def box(a,b):
    """best upper bounds of (Re 1/μ, Re 1/√α) for the angles in [a,b], or None"""
    ph=arb((a+b)/2,(b-a)/2*(1+1e-9)); z=D/2*(1+acb(arb(0),ph).exp()); zc=complex(z); best=None
    if abs(z)<arb('.235'): return [-9.,-9.]
    for d in dd:
        if abs((zc if d[0]=='L' else np.log(1-zc*zc))-d[1])>d[2]: continue
        F=F2(z,d)
        if F is None: continue
        m=mu(F,z)
        if m is None: continue
        mc,p,_=m; mz=mc/z; iz=mc.conjugate()/(abs(mc)**2)                         # 1/μ in the disc about 1/mc of radius p/(|mc|(|mc|-p))
        sg=1-z*z; q=(F-((2*sg.log()+F.log())/3).exp())/2/(z*z)
        if not (abs(F)>arb('.38') and ((F-1)/(z*z)).real>0 and mz.real>p/abs(z) and q.real>0 and sg.real>0 and F.real>0): continue
        v=[float((iz.real+p/(abs(mc)*(abs(mc)-p))).upper()),float((isq(q)/z).real.upper())]; best=v if best is None else [min(x,y) for x,y in zip(best,v)]
    return best
def rec(a,b,dep=0):
    global cnt
    v=box(a,b)
    if v is not None and v[0]<T0 and v[1]<T1:
        cnt+=1
        for l in (0,1):
            if v[l]>mm[l]: mm[l]=v[l]; worst[l]=(round((a+b)/2,4),round(abs(D_/2*(1+np.exp(.5j*(a+b)))),4))
        return True
    if dep>=6: print('FAIL',a,b,v,flush=True); return False
    c=(a+b)/2; return rec(a,c,dep+1)&rec(c,b,dep+1)
ed=[0.]                                                                           # subdivision of the angle, finer near z=0.995
while ed[-1]<2.67: zz=D_/2*(1+np.exp(1j*ed[-1])); ed.append(ed[-1]+min(.006,.01*abs(1-zz*zz)))
assert abs(D/2*(1+acb(arb(0),arb(ed[-1])).exp()))<arb('.235')
k,K=(int(sys.argv[1]),int(sys.argv[2])) if len(sys.argv)>2 else (0,1); ok=True
for i in range(k,len(ed)-1,K): ok&=rec(ed[i],ed[i+1])
print('part %d/%d of %d intervals, boxes %d'%(k,K,len(ed)-1,cnt),'max Re 1/μ %.5f'%mm[0],worst[0],'max Re 1/√α %.5f (needed < %.5f)'%(mm[1],T1),worst[1],'OK' if ok else 'NOT COMPLETE')
