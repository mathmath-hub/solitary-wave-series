"""Accurate values near the maximum of F. Equation on the whole line S: θ=K*N, N=(ln V)'/3=cP sinθ/V, V(-∞)=σ, F²=V(∞), P=e^S/sqrt(1+e^{2S}), c=2/π.
Approximation: N_P(S)=Σ g_j G(S-x_j), G(x)=exp(-x²/(2q²)), q=1.7h. θ_P=K*N_P and V_P=σ exp(3∫N_P) have closed forms (enclosed with Arb)."""
import sys,time,numpy as np
from flint import arb,acb,arb_mat,ctx
ctx.prec=140
H=arb(2)/25; h=.08; JA,JB=-562,1200; n=JB-JA+1; Q=H*17/10; PI=arb.pi(); C=2/PI; NRM=Q*(2*PI).sqrt()
DK=arb(1)/16; KM=1400; k_=[DK*j for j in range(1,KM+1)]                      # k<=87.5: remainder of Ĝ e^{-(87.5*.136)²/2}=e^{-70}
w_=[((PI*k/2).tanh()/k)*(-(k*Q)**2/2).exp()*DK*NRM/PI for k in k_]; w0_=PI/2*DK/2*NRM/PI
X0=arb(3); MM=41
def KG(x):
    """(K*G)(x). Truncation and step error below 1e-28 (step: in the strip |Im k|<0.95 it is e^{-2π·.95·16}=1e-41 × e^{.95|x|} × size in the strip)"""
    x=abs(x)
    if x<X0:
        s=w0_
        for k,w in zip(k_,w_): s+=w*(k*x).cos()
        return s+arb(0,1e-28)
    s=arb(0); r2=arb(2).sqrt()
    for m in range(1,MM+1,2):
        e=(arb(m*m)*Q*Q/2).exp()/m; s+=e*((-m*x).exp()*((m*Q*Q-x)/(Q*r2)).erfc()+(m*x).exp()*((m*Q*Q+x)/(Q*r2)).erfc())
    return s*NRM/PI+arb(0,1)*arb("1e-26")*(X0-x).exp()   # remainder for m>41: split at |r|=x/2, K_tail<=e^{-43x/2}, G<=e^{-(x/2)²/(2q²)}
def EG(x): return NRM/2*(1+(x/(Q*arb(2).sqrt())).erf())
def GG(x): return (-(x/Q)**2/2).exp()
def Pf(S): e=S.exp(); return e/(1+e*e).sqrt()
