"""Prime-free equation. s = imaginary time, v=u(s) the small periodic orbit around u=0 (period 2 pi M0, mean vbar):
   -v'' = v - 2v^3 - tau( v - M0 (v - vbar) + chi ),   energy constant fixed by  c = tau*M0*mean(v^2),
   (dv/ds)^2 = -(a v^2 - v^4 + 2 b v + c).
The outer turning point of the SAME energy curve (the crest of the real-time wave) is compared with sum R_k tau^k.
The orbit is integrated directly as an ODE (no expansion, no primes)."""
import numpy as np
from mpmath import mp,mpf,odefun,findroot,polyroots,quad,pi,sqrt,matrix,cos
from universal_q import R
mp.dps=30
def roots(a,b,c):
    r=sorted([x.real for x in polyroots([-1,0,a,2*b,c],maxsteps=200,extraprec=200)])
    return r            # r0~-1, r1,r2 ~0, r3~1
def means_ode(a,b,c,n=4000):
    """Runge-Kutta over one period with v,int v,int v^2; period from quadrature-free event (half period)"""
    r=roots(a,b,c)
    f=lambda y:np.array([y[1],-(a*y[0]-2*y[0]**3+b),y[0],y[0]**2],dtype=object)
    y=np.array([r[2],mpf(0),mpf(0),mpf(0)],dtype=object); h=mpf(1)/50; T=mpf(0)
    def rk(y,h):
        # 8 stage-free: Richardson-extrapolated RK4 (order 6)
        def step(y,h):
            k1=f(y);k2=f(y+h/2*k1);k3=f(y+h/2*k2);k4=f(y+h*k3);return y+h/6*(k1+2*k2+2*k3+k4)
        A=step(y,h);B=step(step(y,h/2),h/2);return B+(B-A)/15
    while True:                       # half period: velocity returns to 0
        z=rk(y,h)
        if T>1 and z[1]>=0: break
        y=z;T+=h
    d=mpf(0)
    for _ in range(8):
        z=rk(y,d);d-=z[1]/f(z)[1]
    z=rk(y,d);T+=d
    return 2*T/(2*pi),2*z[2]/(2*pi),2*z[3]/(2*pi)   # M0, M1, M2
def solve(tau,chi):
    a,b,c=mpf(1),-tau*chi/(1-tau),mpf(0); c=3*tau*b*b/(2+tau)
    for _ in range(60):
        M0,M1,M2=means_ode(a,b,c)
        n=(1-tau+tau*M0,-tau*(M1+chi),tau*M2)
        e=max(abs(x-y) for x,y in zip(n,(a,b,c)));a,b,c=n
        if e<mpf(10)**-13:break
    return roots(a,b,c)[3],a,b,c,M0,M1/M0
if __name__=="__main__":
    K=16
    for chi in (1,-1):
        z=R(chi,K)[0]
        print("chi",chi,"R:",*z[:8]); print("  |R_k|^(1/k):",[round(abs(float(x))**(1/k),2) for k,x in enumerate(z) if k and x])
        for t in ("0.01","0.02","-0.02","0.04"):
            tau=mpf(t);u,a,b,c,M0,vb=solve(tau,chi)
            s=sum(mpf(x.numerator)/x.denominator*tau**k for k,x in enumerate(z))
            print("  tau",t,"crest(ODE)",mp.nstr(u,16),"series",mp.nstr(s,16),"diff",mp.nstr(u-s,2),"next term",mp.nstr(abs(mpf(z[-1].numerator)/z[-1].denominator*tau**(K-1)),2),"M0",mp.nstr(M0,8),flush=True)
