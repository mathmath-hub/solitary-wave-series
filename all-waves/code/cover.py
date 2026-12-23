"""The boundary is covered by the sequence of discs (Arb). The curve is cut into small boxes; we check that the sets of boxes inside disc j follow each other without a gap in the order of j."""
import numpy as np
from ball import arb,acb
D=arb('0.995'); PI=arb.pi()
def run(side,N=6000):
    d=np.load('discs_%s.npz'%side); c,dl=d['c'],d['dl']
    # angle of the intersection of the arc and the cut (Re log σ=-1.3): z=D/2(1+e^{iφ}), |1-z²|=e^{-1.3}
    f=lambda p:abs(1-(D/2*(1+acb(p.cos(),p.sin())))**2).log()+arb('1.3'); a,b=arb(0),arb(3)
    for _ in range(90):
        m=((a+b)/2).mid()
        if f(m)<0: a=m
        else: b=m
    ph=a; ymax=(1-(D/2*(1+acb(ph.cos(),ph.sin())))**2).log(); boxes=[]
    zc=lambda y:(1-acb(arb('-1.3'),y).exp()).sqrt()
    iv=lambda k:arb((2*k+1)/(2*N),1.00001/(2*N))
    arc=lambda p:D/2*(1+acb(p.cos(),p.sin())); im=ymax.imag
    if side=='L':
        cut=[zc(im*iv(k)*arb(1,1e-12)) for k in range(N)]; ar=[arc(ph+(PI-ph)*iv(k)) for k in range(N)]                 # real axis -> intersection -> origin
        if im<0: pass
    else:
        cut=[acb(arb('-1.3'),im*iv(k)*arb(1,1e-12)) for k in range(N)]; ar=[(1-arc(ph*(1-iv(k)))**2).log() for k in range(N)]
    boxes=cut+ar; M=len(boxes); X=np.array([[float(z.real.mid()),float(z.imag.mid()),float(z.real.rad())+float(z.imag.rad())+1e-15] for z in boxes]); s=np.sign(X[N//2,1])*np.sign(c.imag[len(c)//3]); X[:,1]*=s
    J=[np.nonzero(np.hypot(X[:,0]-q.real,X[:,1]-q.imag)+X[:,2]<r*(1-1e-12))[0] for q,r in zip(c,dl)]
    ok=all((np.diff(t)==1).all() and len(t) for t in J); o=np.argsort([t[0] for t in J]); seq=(o==np.arange(len(c))).all() or (o==np.arange(len(c))[::-1]).all(); J=[J[k] for k in o]; link=min(J[k][-1]-J[k+1][0] for k in range(len(J)-1))
    print(side,'discs',len(c),'ranges contiguous',ok,'in order',seq,'overlap of neighbours (least number of boxes)',link,'ends',J[0][0]==0,J[-1][-1]==M-1)
run('R',60000); run('L',60000)
