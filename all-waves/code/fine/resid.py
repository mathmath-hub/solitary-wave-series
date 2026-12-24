"""For each w_j: a proved bound for the difference between the accurate solution θ_f=K*N_P and the true one. Usage: python3 resid.py j..."""
from base import *
import pickle,os
sys.path.insert(0,'..'); import judge_r as JR
NC=26; WC=arb('-3.985'); WH=arb('0.1'); wn=lambda j:WC+WH*(PI*(2*j+1)/(2*NC)).cos()
ML=28; DEL=.2; t0=time.time(); cl=[(1+(PI*(2*l+1)/(2*ML)).cos())/2 for l in range(ML)]          # Chebyshev points in the cell [x_i,x_i+h]
rho=(DEL/(h/2))+np.sqrt((DEL/(h/2))**2+1); XR=h/2*(rho+1/rho)/2; LAM=2/np.pi*np.log(ML)+1.001; up=lambda v:float(abs(v).upper())*(1+1e-14)
gf=lambda x:np.exp(-(x/(1.7*h))**2/2); BL=np.exp(DEL**2/2/(1.7*h)**2)*1.0001
def load(j): return [arb(v) for v in pickle.load(open('g_%02d.pkl'%j,'rb'))]
def toep(fn): return arb_mat(n,n,[v for i in range(n) for v in fn[n-1+i-np.arange(n)]])
def crude(fn):                                                              # Σ|g_j| fn(max(0,|x_i+h/2-x_j|-XR))
    d=np.maximum(abs(np.arange(-(n-1),n)*h+h/2)-XR,0); return np.array([fn(v) for v in d])
JS=list(map(int,sys.argv[1:])); gs=[load(j) for j in JS]; W=[wn(j) for j in JS]; X=[H*j for j in range(JA,JB+1)]
R=[np.zeros(n) for _ in JS]; Vs=[None]*len(JS); TH=[[] for _ in JS]
Gm=arb_mat(n,len(JS),[gs[k][i] for i in range(n) for k in range(len(JS))])
for l in range(ML):
    T=[np.array([f(H*m+H*cl[l]) for m in range(-(n-1),n)],object) for f in (KG,EG,GG)]; a,b,d=[toep(t)*Gm for t in T]
    for k in range(len(JS)):
        sig=W[k].exp(); r=np.zeros(n); th=np.zeros(n); lv=np.zeros(n)
        for i in range(n):
            E=(3*b[i,k]).exp()*sig; r[i]=up(d[i,k]-C*Pf(X[i]+H*cl[l])*a[i,k].sin()/E); th[i]=float(a[i,k].mid()); lv[i]=float(E.mid())
        R[k]=np.maximum(R[k],r); TH[k].append(th); Vs[k]=lv
    if l%7==0: print(l,'%.0fs'%(time.time()-t0),['%.1e'%x.max() for x in R],flush=True)
kg0=[float(KG(H*m/4).mid()) for m in range(0,4*n+8)]; KGf=lambda x:kg0[int(x/(h/4))]*1.0001+1e-30      # decreasing function, so the value at the left grid point is an upper bound
cG,cK=crude(gf)*1.0001,crude(KGf); I=np.arange(n)
np.savez('res_%s.npz'%('_'.join(sys.argv[1:])),R=np.array(R),TH=np.array(TH),V=np.array(Vs))
for k,j in enumerate(JS):
    ag=np.array([up(v) for v in gs[k]]); D=n-1+I[:,None]-I[None,:]; Nt=BL*(cG[D]@ag); tt=BL*(cK[D]@ag); w=float(W[k].mid()); sg=np.exp(w); x=(I+JA)*h
    lnV=np.log(Vs[k]); iV=np.exp(-lnV+3*Nt*(.3+h)); Pt=np.minimum(1,np.exp(x+h/2+XR)); M=Nt+2/np.pi*Pt*np.sinh(tt)*iV; terr=4*M*rho**-(ML-1)/(rho-1); r=LAM*R[k]+terr
    print(j,'residual at the nodes %.1e  between %.1e M %.1e Σ|g| %.1f'%(R[k].max(),terr.max(),M.max(),ag.sum()),'%.0fs'%(time.time()-t0),flush=True); np.savez('rb_%02d.npz'%j,r=r,x=x,th=np.array(TH[k]),V=Vs[k],ag=ag,Nt=Nt,tt=tt)
