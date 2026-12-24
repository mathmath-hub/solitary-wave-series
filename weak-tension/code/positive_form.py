"""Check of the positive form. P=((1+s)/(1-s))^2, Q=P(t-2), r=s(t-2), y_t=(P-Q)/2 and
 (s+r)-B(s-r)_t - y/2 = y/2[(1+s)^2(1+r)^2-1] - s r(s+r) - B(s_t r^2 - r_t s^2).
(1) symbolic check of the identity, (2) S=transform of s by the Volterra equation; Lambda=2 N_s(z1)
compared with stokes_B.py (floating point), (3) minimum of the cubic kernel, (4) KdV5 constant against resonance_check."""
import numpy as np, sympy as sp, sys
from stokes_B import solve, series, z1
s,r,st,rt,y,B=sp.symbols('s r st rt y B')
eu=(1+s)*(1+r)/((1-s)*(1-r)); wt=2*st/(1-s**2)-2*rt/(1-r**2)
lhs=((eu-1/eu)/2-B*wt-y*eu)*(1-s**2)*(1-r**2)/2
rhs=(s+r)-B*(st-rt)-y/2-(y/2*((1+s)**2*(1+r)**2-1)-s*r*(s+r)-B*(st*r**2-rt*s**2))
print('identity residual:',sp.simplify(lhs-rhs))
def lam_s(B,n):
    zz=z1(B); h=zz/n; z=np.arange(n+1)*h; e=np.exp(-2*z); a=1/3-B
    b=[float(x) for x in series(B,14)]
    names='S R G Gr Y s2 r2 sr K'.split(); X={k:np.zeros(n+1) for k in names}
    # G: transform of P-1 = 4s/(1-s)^2 : with q=s/(1-s): G=4(q+q^2). q=s+s q
    q=np.zeros(n+1); qq=np.zeros(n+1); S,R,Y,s2,r2,sr=[X[k] for k in ('S','R','Y','s2','r2','sr')]
    K=np.zeros(n+1)  # transform of (1+s)^2(1+r)^2-1
    zS=np.zeros(n+1); zR=np.zeros(n+1); m=int(min(.4*zz,.8)/zz*n)
    # start: get S on [0,m] from V by the relation; V=(1-e)/(2z)*G
    for j in range(1,n+1):
        cv=lambda f,g: h*np.dot(f[1:j],g[j-1:0:-1])
        s2[j]=cv(S,S); r2[j]=cv(R,R); sr[j]=cv(S,R); qq[j]=cv(q,q)
        qn=cv(S,q)                                   # q=S+qn
        Gn=4*(qn+qq[j]); c=(1-e[j])/(2*z[j])
        s2r=cv(s2,R); sr2=cv(S,r2); s2r2=cv(s2,r2)
        Kn=s2[j]+r2[j]+4*sr[j]+2*s2r+2*sr2+s2r2      # K=2(S+R)+Kn
        N=.5*cv(Y,K)+.5*c*Gn-s2r-sr2-B*(cv(zS,r2)-cv(zR,s2))
        d=(1+e[j])-B*z[j]*(1-e[j])-(1-e[j])/z[j]
        if j<=m:
            V=sum(bi*z[j]**(2*i+1) for i,bi in enumerate(b)); S[j]=(V/c-Gn)/4
        elif j<n: S[j]=N/d
        R[j]=e[j]*S[j]; zS[j]=z[j]*S[j]; zR[j]=z[j]*R[j]; q[j]=S[j]+qn; Y[j]=c*(4*S[j]+Gn); K[j]=2*(S[j]+R[j])+Kn
        last=N
    return last,S[1:n].min(),e
for B0 in (0.33,0.3,0.2,0.1,0.05,0.03):
    zz=z1(B0); base=max(400,int(60*zz)); b=[float(x) for x in series(B0,14)]
    v=[solve(B0,n,b,int(min(.5*zz,.8)/zz*n))[1] for n in (2*base,4*base)]; L1=(4*v[1]-v[0])/3
    w=[lam_s(B0,n) for n in (2*base,4*base)]; L2=2*z1(B0)*0+2*(4*w[1][0]-w[0][0])/3
    print(f'B={B0} z1={zz:.3f} Lambda={L1:.6g} from s={L2:.6g} ratio={L1/L2:.5f} min S={min(w[0][1],w[1][1]):.2g}',flush=True)
rng=np.random.default_rng(0); Zs=10**rng.uniform(-3,3,(400000,3)); e=np.exp(-2*Zs); Z=Zs.sum(1); Bm=np.minimum(1/3,(Z/np.tanh(Z)-1)/Z**2); a=(1-e)/Zs
pos=sum(a[:,i]*(1+e[:,j]*e[:,k]+2*(e[:,j]+e[:,k])) for i,j,k in((0,1,2),(1,0,2),(2,0,1)))
neg=e.sum(1)+e[:,0]*e[:,1]+e[:,0]*e[:,2]+e[:,1]*e[:,2]+Bm*(Zs[:,0]*e[:,1]*e[:,2]+Zs[:,1]*e[:,0]*e[:,2]+Zs[:,2]*e[:,0]*e[:,1])
print('cubic kernel: min pos/neg =',(pos/neg).min(),' max B Z =',(Bm*Z).max())
# KdV5: z^2(1-z^2)V=V*V, V=6z+...
import mpmath as mp
c=[mp.mpf(6)]
for k in range(1,400):   # coefficient of z^{2k+1}; conv z^i*z^j=i!j!/(i+j+1)! z^{i+j+1}
    s0=sum(c[i]*c[k-i]*mp.beta(2*i+2,2*(k-i)+2) for i in range(1,k)); lin=2*c[0]*mp.beta(2,2*k+2)
    c.append((c[k-1]+s0)/(1-lin))
L5=2*c[-1]-c[len(c)//2-1]; print('KdV5 Lambda ~',mp.nstr(c[-1],8),mp.nstr(L5,8))
for ep,pred in((.125,1.1534e-7),(.15,4.9822e-6),(.2,4.6279e-4),(.25,5.8564e-3)):
    z0=np.sqrt(1+ep*ep); lam=pred*(ep*ep+z0*z0)*2*z0/(2*np.pi*ep); print(ep,'lambda*eps^3*exp(pi z0/eps)=',lam*ep**3*np.exp(np.pi*z0/ep))
