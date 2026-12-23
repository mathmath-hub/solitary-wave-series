"""Upper bound of F for the larger σ, [-1.3,-0.5] (w=log σ). Uses only the ball of the left region (v in discs_L, checked by run_iv.py L).
 For real z we have 0<θ<π/2, so sinθ<=θ. θ=z³ϑ, ϑ=ϑ_P+e, |e_i|<=max_{∂Ω_L}v_i (log ũ_i is harmonic, so it is bounded by its maximum on the boundary).
 θ is odd, so ∫_0^∞ϑ_P dξ=Σ_j g_j∫_{cell j}(∫_{-s}^{s}H)ds, ∫_{-s}^sH=m-2Σ_k(a_k/b_k)e^{-b_k s} (a_k,b_k>0, m=z²c0/(c0-1)=2Σa_k/b_k).
 The terms with k>=1 are dropped for g_j>0, and for g_j<0 bounded by the full mass m-2a_0/b_0. F²=1-z²+z²·3q∫sin(z³ϑ)/z³ <= 1-z²+3qz²(∫ϑ_P+E)."""
import numpy as np,sys
from ball import arb,acb,fa
from flint import ctx
ctx.prec=80
import jl
s=jl.Reg('regL_f.npz'); v=np.load('discs_L.npz')['v']; n=s.n; up_=lambda x:arb(float(x)); ha=[y-x for x,y in zip(s.ga,s.ga[1:])]
E=sum((up_(a)*h for a,h in zip(v[:,:n].max(0),ha)),arb(0))*arb('1.0001')+up_(v[:,n].max())/arb('0.07')*arb('1.0001')
def one(w):
    z=(1-w.exp()).sqrt(); T=[t.real for t in s.Tz(acb(z),s.pg)]; m=sum((t*up_(c) for t,c in zip(T,s.cm)),arb(0)); mu=m*z; c0=mu.tan()/mu; q=(up_(s.ro)*w).exp()/m
    assert mu>0 and mu<1.5 and c0>1
    ms=z*z*c0/(c0-1); a=z*c0*c0*mu/(1+c0*c0*mu*mu-c0)*q; b=mu*q/z; assert a>0 and b>0; r=ms-2*a/b; assert r>0
    g=[sum((t*up_(c) for t,c in zip(T,col)),arb(0)) for col in s.cg.T]; ex=[(-b*x).exp() for x in s.ga]; I=arb(0)
    for gj,h,e0,e1 in zip(g,ha,ex,ex[1:]): I+=gj*(ms*h-2*a/(b*b)*(e0-e1))+(arb(0) if gj>0 else abs(gj)*r*h)
    return 1-z*z+3*q*z*z*(I+E),I
if __name__=='__main__':
    k,K,N=map(int,sys.argv[1:4]); w0,w1=-1.3,-.5; mx=0; print('E',E,'discs of the ball',len(v))
    for j in range(k,N,K):
        w=arb(w0)+(arb(w1)-w0)*arb((2*j+1)/(2*N),1.0000001/(2*N)); F2,I=one(w); b=float(F2.upper()); assert np.isfinite(b); mx=max(mx,b)
        if (j//K)%(N//K//8)==0: print(float(w.mid()),b**.5,float(I.rad()),flush=True)
    print('max F <=',mx**.5,'(less than 1.2942:',mx**.5<1.2942,')')
