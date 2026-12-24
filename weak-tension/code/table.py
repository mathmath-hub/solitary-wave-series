"""Extrapolated Lambda(B) (second-order grid, Richardson twice). Not a proof."""
from stokes_B import solve, series, z1
for B in (0.3,0.2,0.1,0.05,0.03):
    zz=z1(B); b=[float(x) for x in series(B,14)]; r=[]
    for n in (4000,8000,16000,32000):
        r.append(solve(B,n,b,int(min(.5*zz,.8)/zz*n))[1])
    # h^2 log h terms make the plain rate slightly lower; show both columns
    t=[(4*r[i+1]-r[i])/3 for i in range(3)]; print(B,round(zz,4),*['%.5g'%v for v in r],'|',*['%.5g'%v for v in t],flush=True)
