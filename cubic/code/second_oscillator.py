"""Second program for Theorems 3 and 4, written independently of mean_wave.py.
(1) periods M_j by integration over |u|=1/2, system (10) at complex tau, Taylor coefficients by Cauchy's integral, against the exact R_k
(2) the equation of motion (12)-(13) by Fourier series, then the outer zero at the same energy
(3) both sequences from the two outer zeros of one solution   (4) controls: leaving out one term"""
import re, mpmath as mp
src=open('second_residues.py').read(); ns={'F':__import__('fractions').Fraction}
exec(src[src.index('def Rk'):src.index('K=7;')],ns); K=11; RR={s:ns['Rk'](s,K) for s in(1,-1)}
mp.mp.dps=40; NQ=256; U=[mp.mpf(1)/2*mp.expjpi(mp.mpf(2)*j/NQ) for j in range(NQ)]
def per(a,b,c):
    S=[mp.sqrt(a-u*u+2*b/u+c/(u*u)) for u in U]          # sqrt(P)/u, principal branch
    return [sum(u**j/s for u,s in zip(U,S))/NQ for j in range(3)]
def solve(t,chi,n=70):
    a,b,c=mp.mpf(1),mp.mpf(0),mp.mpf(0)
    for _ in range(n):
        M=per(a,b,c); new=(1-t+t*M[0],-t*(M[1]+chi),t*M[2]); e=max(abs(x-y) for x,y in zip(new,(a,b,c))); a,b,c=new
        if e<mp.mpf(10)**-34: break
    return a,b,c
def outer(a,b,c,x):
    for _ in range(40): x-=(a*x*x-x**4+2*b*x+c)/(2*a*x-4*x**3+2*b)
    return x
r=mp.mpf('0.03'); n=32
for chi in(1,-1):
    vals=[]
    for j in range(n//2+1): 
        t=r*mp.expjpi(mp.mpf(2)*j/n); A=solve(t,chi); vals.append((outer(*A,mp.mpf(1)),outer(*A,mp.mpf(-1))))
    full=vals+[tuple(mp.conj(x) for x in vals[n-j]) for j in range(n//2+1,n)]
    ck=lambda w,k:mp.re(sum(full[j][w]*mp.expjpi(-mp.mpf(2)*j*k/n) for j in range(n))/n/r**k)
    ex=lambda s,k:mp.mpf(RR[s][k].numerator)/RR[s][k].denominator
    print('(1) χ',chi,'max relative difference of coefficients, k<%d'%K,mp.nstr(max(abs(ck(0,k)/ex(chi,k)-1) for k in range(K)),3),
          ' (3) minus the zero near -1, against the sequence for chi=%d'%-chi,mp.nstr(max(abs(-ck(1,k)/ex(-chi,k)-1) for k in range(K)),3))
print('R_k for 7<=k<11',[str(RR[1][k]) for k in range(7,K)],[str(RR[-1][k]) for k in range(7,K)])
# (2) v(θ)=Σ v_n cos nθ, s=M0 θ。-v''=v-2v^3-τ[v-M0(v-v0)+χ], energy constant c evaluated at theta=0, c=tau M0<v^2>
mp.mp.dps=30; H=10; Q=32; th=[2*mp.pi*j/Q for j in range(Q)]
def hb(t,chi,mean=1,force=1,energy=1):
    def res(*z):
        M0,v=z[0],z[1:]; V=[sum(x*mp.cos(k*y) for k,x in enumerate(v)) for y in th]; 
        out=[]
        for q in range(H+1):
            f=[mp.cos(q*y) for y in th]
            n3=sum(x**3*g for x,g in zip(V,f))/Q*(1 if q==0 else 2)
            out.append(-(q*q)*v[q]/M0**2*(-1)*1-(v[q]-2*n3-t*(v[q]-(M0*(v[q]-(v[0] if q==0 else 0)) if mean else 0)+(chi*force if q==0 else 0))))
        a=1-t+t*M0*mean; b=-t*(M0*v[0]*mean+chi*force); w=V[0]
        c=-(a*w*w-w**4+2*b*w); m2=sum(x*x for x in V)/Q
        out.append((c-t*M0*m2*energy)/t**2); return out
    z0=[mp.mpf(1)-0*t,t*chi,-t*chi]+[mp.mpf(0)]*(H-1); z0[0]+=t*t
    s=mp.findroot(res,z0,tol=1e-40,maxsteps=30); M0,v=s[0],list(s[1:]); V=[sum(x*mp.cos(k*y) for k,x in enumerate(v)) for y in th]
    a=1-t+t*M0*mean; b=-t*(M0*v[0]*mean+chi*force); c=-(a*V[0]**2-V[0]**4+2*b*V[0]); return outer(a,b,c,mp.mpf(1)),M0,v[0]
for chi in(1,-1):
    for t in('0.01','-0.01','0.02'):
        t=mp.mpf(t); s=sum(mp.mpf(x.numerator)/x.denominator*t**k for k,x in enumerate(RR[chi])); h=hb(t,chi)
        print('(2) χ',chi,'τ',mp.nstr(t,3),'difference',mp.nstr(h[0]-s,3),' truncation',mp.nstr(abs(t)**K*abs(float(RR[chi][-1]))*7,2),' mean',mp.nstr(h[2],6))
t=mp.mpf('0.01'); s=sum(mp.mpf(x.numerator)/x.denominator*t**k for k,x in enumerate(RR[1]))
for nm,kw in(('without the mean term',dict(mean=0)),('with c=0 instead of the energy condition',dict(energy=0))): print('(4)',nm,mp.nstr(hb(t,1,**kw)[0]-s,3))
