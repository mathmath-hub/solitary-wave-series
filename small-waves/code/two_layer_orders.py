r"""Two layers: does the error of the Borel sum decrease with the order?  Not part of a proof.
Usage: python two_layer_orders.py CASE ORDER    (CASE = 1,2,3)
"""
import sys,time,numpy as np,mpmath as mp
from two_layer_check import *
C={'1':((1,.8,1,2),(.2,.25,.3,.35,.4)),'2':((1,.5,1,3),(.2,.3,.4,.45)),'3':((1,.8,2,1),(.15,.2,.25,.3))}
(R1,R2,H1,H2),es=C[sys.argv[1]];N=int(sys.argv[2]);t0=time.time()
a,_=series(fmpq(R1),fmpq(round(10*R2),10),fmpq(H1),fmpq(H2),N);y1=root(R1,R2,H1,H2)
print('case',R1,R2,H1,H2,'series',round(time.time()-t0),'s');Ms=[m for m in (6,8,10,12,14,16,18,20,22,24,26) if m<=N]
print('mu    '+' '.join(f'order{m:<5}' for m in Ms)+' best truncation')
for e in es:
    d=direct(R1,R2,H1,H2,e,float(borel(a,e,y1)[0]))[0]
    t=[float(x)*e**(2*n) for n,x in enumerate(a)];ps=np.cumsum(t);j=1+int(np.argmin(np.abs(t[1:])))
    print(f'{e:<5}',' '.join(f'{float(borel(a[:m+1],e,y1)[0])-d:<10.1e}' for m in Ms),f'{ps[j]-d:.1e} (n={j})',flush=True)
