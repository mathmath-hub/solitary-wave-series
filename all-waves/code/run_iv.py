"""python3 run_iv.py R|L k K : checks the discs j≡k (mod K) in interval arithmetic. For the ball v (discs_*.npz, only candidate numbers) it checks G_j(maximum on the arc) < minimum on the arc."""
import sys,os,time,json,numpy as np; from ball import B,up
side,k,K=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); t0=time.time(); d=np.load('discs_%s.npz'%side); v=d['v']; N=len(v); a=np.r_[v[:1],v[:-1]]; b=np.r_[v[1:],v[-1:]]
# geometric mean at the border to a neighbour, linear in the logarithm in between
e1,e2=np.sqrt(v*a),np.sqrt(v*b); hi=np.maximum(v,np.maximum(e1,e2))*(1+1e-14); lo=np.minimum(v,np.minimum(e1,e2))*(1-1e-14)
if side=='R': import jr as M; s=M.Reg('regR_e.npz')
else: import jl as M; s=M.Reg('regL_f.npz')
print('preparation %.0fs'%(time.time()-t0),flush=True); out='res_%s.jsonl'%side; done={json.loads(l)['j'] for l in open(out)} if os.path.exists(out) else set(); n=s.n
for j in range(k,N,K):
    if j in done: continue
    c,dl=complex(d['c'][j]),float(d['dl'][j]); r=dict(j=j,c=[c.real,c.imag],dl=dl)
    try:
        o=s.disc(c,dl) if side=='R' else s.disc(c,dl,int(d['K1'][j])); Y,G=s.setup(o); y=G((B(hi[j][:n]),)+tuple(B(x) for x in hi[j][n:])); y=np.concatenate([np.atleast_1d(up(x)) for x in y]); r['ratio']=float((y/lo[j]).max()*(1+1e-15)); r['ok']=bool((y<lo[j]).all())
    except AssertionError as e: r['ok']=False; r['why']=str(e)
    r['t']=round(time.time()-t0); print(r,flush=True); open(out,'a').write(json.dumps(r)+'\n')
