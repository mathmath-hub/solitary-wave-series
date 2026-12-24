"""Numerical illustration for "Speeds at which a light pulse moves without ripples". Not part of a proof.
Modified equation P(k) u^ = [ |u|^2 u - g|u|^4 u ]^ - sum_j lambda_j chi_j, P=(1+k^2) q(k), u^ real (not even),
one number lambda_j for each real zero K_j of q; printed lambda are scaled by exp(pi|K|/2)|K|^(-3/2)."""
import numpy as np
from scipy.optimize import brentq,fsolve
g=0.18; b=np.sqrt(1-16*g/3); al=.5*np.arccosh(1/b)
def u0hat(kp,s=1.45,dx=.005):
    xi=np.arange(-45,45,dx); q=1+b*np.cosh(2*(xi+1j*s))
    r=np.exp(-.5*(np.log(np.abs(q))+1j*np.unwrap(np.angle(q)))); i0=len(xi)//2
    if (r[i0]*np.conj(np.exp(-.5*np.log(q[i0]+0j)))).real<0: r=-r
    return (np.array([(2*r*np.exp(1j*kk*xi)).sum()*dx for kk in kp])*np.exp(-kp*s)/(2*np.pi)).real
def lam(q,K,h=0.1,kmax=22.):
    n=int(kmax/h)
    while min(abs(np.arange(-n,n+1)*h-x).min() for x in K)<h/20: h*=1.0037
    k=np.arange(-n,n+1)*h; U=u0hat(k[n:]); u=np.concatenate([U[:0:-1],U])
    P=(1+k*k)*q(k); I=np.arange(2*n+1)[:,None]-np.arange(2*n+1)[None,:]+n
    ok=(I>=0)&(I<=2*n); I=np.where(ok,I,0); M=lambda v:np.where(ok,v[I],0)*h
    chi=[np.exp(-(k-x)**2) for x in K]; ip=[np.sinc((x-k)/h) for x in K]
    for it in range(14):
        w=u[::-1]; A=M(u); B=M(w); Iu=B@u; T=M(Iu); uu=A@u
        N3=T@u; N=N3-g*(T@N3)
        # d/du: 2|u|²-3g|u|⁴ ; d/dubar: u²-2g|u|²u²
        J=2*T-3*g*M(T@Iu)+(M(uu)-2*g*M(T@uu))[:,::-1]
        R=P*u-N; Ja=np.diag(P)-J
        for c,i in zip(chi,ip): R=R+(i@N)*c; Ja=Ja+np.outer(c,i@J)
        du=np.linalg.solve(Ja,-R); u=u+du
        if abs(du).max()<1e-13: break
    return np.array([(i@N)*np.exp(np.pi*abs(x)/2)*abs(x)**-1.5 for i,x in zip(ip,K)]),abs(du).max()
if __name__=='__main__':
    print('alpha',al,' expected spacing pi/alpha =',np.pi/al)
    print('(1) third-order dispersion P=(1+k^2)(1-eps k), one resonance')
    F=lambda k0:lam(lambda k:1-k/k0,[k0])[0][0]
    ks=np.arange(4.9,14.6,.7); v=[]
    for K in ks: a,e=lam(lambda k:1-k/K,[K]); v.append(a[0]); print(f'k0={K:.2f} scaled={a[0]:+.4f} newton={e:.0e}')
    z=[brentq(F,ks[i],ks[i+1],xtol=1e-5) for i in range(len(ks)-1) if v[i]*v[i+1]<0]
    print('zeros k0:',z,' (αk0-3π/4)/π:',[(al*x-.75*np.pi)/np.pi for x in z],' value with half the step',[lam(lambda k:1-k/x,[x],h=.05)[0][0] for x in z[:2]])
    print('(2) moving pulses P=(1+k^2)(1-k/Kp)(1+k/Km), two resonances')
    G=lambda p:lam(lambda k:(1-k/p[0])*(1+k/p[1]),[p[0],-p[1]])[0]
    for n1,n2 in ((1,1),(2,1),(2,2),(3,2)):
        s=np.array([(n1+.75)*np.pi/al,(n2+.75)*np.pi/al]); sol,_,ier,_=fsolve(G,s,full_output=1,xtol=1e-9)
        print((n1,n2),'start',s,'solution',sol,'residual',abs(G(sol)).max(),'ok',ier, '(αK-3π/4)/π',(al*sol-.75*np.pi)/np.pi)
