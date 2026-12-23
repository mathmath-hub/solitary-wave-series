# F^2 on the boundary discs: V_n (Taylor, ball) + error bound from the ball of run_iv
import sys,os,time,pickle,numpy as np; os.chdir(os.path.dirname(os.path.abspath(__file__)))
import inspect, textwrap
from ball import *; import ball as Q
side,k,K=sys.argv[1],int(sys.argv[2]),int(sys.argv[3])
import judge_l as J
sl=inspect.getsource
if side=='L':
    import jl as M
    # patch disc
    src=textwrap.dedent(sl(M.Reg.disc)); a="o={}; assert (iV5.m>0).all(),'lower bound of V'"; assert a in src
    src=src.replace(a,a+"; o['CV']=(Cv.m[:,-1].copy(),Cv.r[:,-1].copy(),float((VB[-1]*f5).hi()))"); ns=dict(M.__dict__); exec(src,ns); M.Reg.disc=ns['disc']
    osrc=textwrap.dedent(sl(J.Reg.setup)); 
    b1="gT=mT*tT+r4*tT**3/6*cT*vT"; assert b1 in osrc
    b2="DT=ET+E2T;"; assert b2 in osrc
    class FakeJ: pass
    new=osrc.replace(b1,b1+"; s.dbT=dT").replace(b2,b2+" s.DT=DT;")
    og=inspect.getsource
    M.inspect=type('I',(),{'getsource':staticmethod(lambda f:new)})
    s=M.Reg('regL_f.npz')
else:
    import jr as M, judge_r as JR
    src=textwrap.dedent(sl(M.Reg.disc)); a="iv3=B(inf.lo());"; assert a in src
    src=src.replace(a,a+" o['CV']=(Cv.m[:,-1].copy(),Cv.r[:,-1].copy(),float((VB[-1]*f2).hi()));"); ns=dict(M.__dict__); exec(src,ns); M.Reg.disc=ns['disc']
    osrc=textwrap.dedent(sl(JR.Reg.setup)); b1="assert VT>0;"; b2="DT=ET+E2T"; assert b1 in osrc and b2 in osrc
    new=osrc.replace(b1,b1+" s.dbT=dv[-1]+3*c*h*psup[-1]+3*c*pT*shh(tT);").replace(b2,b2+"; s.DT=DT",1)
    M.inspect=type('I',(),{'getsource':staticmethod(lambda f:new)}); s=M.Reg('regR_e.npz')
d=np.load('discs_%s.npz'%side); v=d['v']; N=len(v); a=np.r_[v[:1],v[:-1]]; b=np.r_[v[1:],v[-1:]]
e1,e2=np.sqrt(v*a),np.sqrt(v*b); hi=np.maximum(v,np.maximum(e1,e2))*(1+1e-14); lo=np.minimum(v,np.minimum(e1,e2))*(1-1e-14); n=s.n
SUB={90:(24,.2805,.0022),91:(24,.2845,.0022),92:(24,.2893,.0008)}                                # smaller discs inside disc 24 of the left region: same ball
for j in ([int(x) for x in sys.argv[4].split(',')] if len(sys.argv)>4 else range(k,N,K)):
    J0=j
    if side=='L' and j in SUB:
        j,ph,dl=SUB[j]; c=complex(.4975*(1+np.exp(1j*ph))); assert abs(c-complex(d['c'][j]))+dl<float(d['dl'][j])
    else: c,dl=complex(d['c'][j]),float(d['dl'][j])
    if c==0: continue
    f='F2/F_%s_%02d.pkl'%(side,J0)
    if os.path.exists(f): continue
    t0=time.time(); o=s.disc(c,dl,int(d['K1'][j])) if side=='L' else s.disc(c,dl); Y,G=s.setup(o); y=G((B(hi[j][:n]),)+tuple(B(x) for x in hi[j][n:])); yy=np.concatenate([np.atleast_1d(up(x)) for x in y]); ok=bool((yy<lo[j]).all())
    # e lies in the ball lo -> use DT of ball hi (monotone)
    x=np.minimum(hi[j],yy)                                                       # the fixed point satisfies |e|<=G(x) whenever |e|<=x: iterate to shrink the ball
    if ok:
        for _ in range(12): y=G((B(x[:n]),)+tuple(B(q) for q in x[n:])); x=np.minimum(x,np.concatenate([np.atleast_1d(up(q)) for q in y]))
    r=dict(c=c,dl=dl,CV=o['CV'],dT=float(up(s.dbT)),DT=float(up(s.DT)),ok=ok,ratio=float((yy/lo[j]).max())); pickle.dump(r,open(f,'wb')); print(J0,c,dl,ok,r['ratio'],r['dT'],r['DT'],r['CV'][0][0],r['CV'][2],'%.0f'%(time.time()-t0),flush=True)
