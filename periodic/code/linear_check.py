import numpy as np   # linearised lattice operator L0 of Section 6.4: weighted norms of single rows, and of the inverse of 1-L0. Not part of the proof
for T in (.3,.5,1,2,4):
    E2=1-24*sum(n*np.exp(-2*n*T)/(1-np.exp(-2*n*T)) for n in range(1,300)); N=1500; m=np.arange(1,N+1.); G=lambda l:-4/3*l/(1-np.exp(-2*T*l)); L=np.zeros((N,N)); d=m[:,None]-m[None]
    L+=np.where(d>0,G(np.where(d>0,d,1)),0); L+=np.where(d<0,G(np.where(d<0,-d,1))*np.exp(2*T*np.where(d<0,d,0)),0); L+=G(d*0+m[:,None]+m[None])*np.exp(-2*T*m)[None]
    L*=-9/(m**2-E2)[:,None]; w=(m+1)**2.5; R=(np.abs(L)*w).sum(1)/w
    print(T,[round(R[k],3) for k in (10,30,100,400,1400)],'norm of inverse',(np.abs(np.linalg.inv(np.eye(N)-L))*w).sum(1).__truediv__(w).max())
