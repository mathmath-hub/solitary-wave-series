"""Covers the region Re(1/ε)>=ρ=1/ε*(T) by boxes for a range of T (h=(2/3)/sinh T). Floating-point version; the proof uses cover_iv.py, which takes the grid from here."""
import sys,json,time,numpy as np; from box import *
def estar(T): return min(T/4,1.0)
def Nof(T): return int(np.clip(round(30/T**.9),8,70))
def grid(Tmin):
    hs=[2/3/np.sinh(Tmin)]
    while hs[-1]>0: 
        h=hs[-1]; w=max(h*min(.02*np.arcsinh(2/3/h),.15),0.0004); hs.append(max(0.0,h-w))
    return hs[::-1]
def xb(i,e,h):
    x,(a,b,c,d,f)=i['x'],i['c']; u=(e-i['e0'])/i['de']; v=(h-i['h0'])/i['dh']; return x+u*a+v*b+u*u*c+v*v*d+u*v*f
def dist(i,j,e,h):
    y=xb(i,e,h); z=xb(j,e,h); n=max(len(y),len(z)); y=np.pad(y,(0,n-len(y)));z=np.pad(z,(0,n-len(z))); k=np.arange(n)
    ty=np.exp(k*e) if not i['exp'] else 1; tz=np.exp(k*e) if not j['exp'] else 1
    dd=np.abs(y*ty-z*tz); return WK*dd[0]+WB*dd[1]+2*dd[2:].sum()
def slab(hl,hr):
    h0,dh=(hl+hr)/2,(hr-hl)/2*1.0000001; Tl=np.arcsinh(2/3/hr); Th=np.arcsinh(2/3/hl) if hl>0 else 50
    D=estar(Th); rho=1/D; N=Nof(Tl); x0=start(h0,N); fail=[];boxes=[]
    r0=min(.05,.2*D)
    for _ in range(6):
        L=max(N,int(round(1/r0))); ok,a,b,i=check(0j,r0,h0,dh,N,L,rho,False,x0)
        if ok: break
        r0*=.7
    if not ok: return None,'center'
    from explore import kdv
    i.update(e0=0j,de=r0,h0=h0,dh=dh,a=a,b=b,exp=False,sq=(-r0,-r0,2*r0)); cen=i
    # the solution at ε=0 is the cnoidal wave (compared at the central h)
    kz=start(h0,N); kz=np.array(kz); kd=WK*abs(kz[0]-i['x'][0])+WB*abs(kz[1]-i['x'][1])+2*np.abs(kz[2:]-i['x'][2:]).sum()
    if h0>0:      # tail Σ_{n>N} 2·(2/3)n/sinh(nT)
        Tm=np.arcsinh(2/3/h0); nn=np.arange(N+1,N+400); kd+=2*np.sum(4/3*nn*np.exp(-nn*Tm)/(1-np.exp(-2*nn*Tm)))*1.001
    if not kd<b: return None,'kdv'
    s0=D/8; stack=[(ix*s0,iy*s0,s0) for ix in range(8) for iy in range(4)]; c=D/2
    while stack:
        X,Yy,s=stack.pop(); 
        dx=max(X-c,c-(X+s),0); dy=max(Yy,0)
        if dx*dx+dy*dy>=c*c*(1+1e-12): continue          # outside the region
        if (X+s)**2+(Yy+s)**2<=(r0*.999)**2: continue     # inside the central box
        e0=complex(X+s/2,Yy+s/2); de=s/np.sqrt(2)*1.0000001; ok=False
        if de<.5*abs(e0):
            xs=start(h0,N); good=True; nst=max(8,int(12*abs(e0)/D)); p=0
            for q in np.linspace(0,1,nst+1)[1:]:
                xs=xs*np.r_[1,1,np.exp(np.arange(2,N+1)*(q-p)*e0)]; p=q; xs,good=newton(q*e0,h0,xs,N,True)
                if not good: break
            if good:
                re=e0.real/abs(e0); L=max(N,int(np.ceil(2.4/abs(e0)))); 
                for LL in ((L+N,) if re>.6 else (L,L+N//2)):
                    ok,a,b,i=check(e0,de,h0,dh,N,LL,rho,True,xs)
                    if ok: break
        if ok: i.update(e0=e0,de=de,h0=h0,dh=dh,a=a,b=b,exp=True,sq=(X,Yy,s)); boxes.append(i)
        elif s<D/250: fail.append((X,Yy,s)); 
        else: stack+= [(X+u*s/2,Yy+v*s/2,s/2) for u in(0,1) for v in (0,1)]
        if len(fail)>0: return None,('fail',fail)
    # gluing: all pairs of boxes with a common edge, and the central box
    miss=0; pairs=0; dom=lambda e:abs(e-c)<=c
    for p in range(len(boxes)):
        A=boxes[p];xa,ya,sa=A['sq']
        if min(abs(complex(xa+u*sa,ya+v*sa)) for u in(0,1) for v in(0,1))<r0:
            pts=[complex(xa+u*sa,ya+v*sa) for u in np.linspace(0,1,9) for v in np.linspace(0,1,9)]; pts=[e for e in pts if abs(e)<=r0 and dom(e)]
            if pts:
                pairs+=1; e=pts[len(pts)//2]; g=dist(A,cen,e,h0); th=max(1,1); 
                # the difference of the norms (θ) is bounded by e^{L Re ε}
                fac=np.exp(max(1/r0,N)*e.real)*1.01
                if not (g+cen['a']*fac<A['b'] ): miss+=1
        for q in range(p):
            Bx=boxes[q]; xb_,yb_,sb=Bx['sq']; x1,x2=max(xa,xb_),min(xa+sa,xb_+sb); y1,y2=max(ya,yb_),min(ya+sa,yb_+sb); t=1e-9
            if x2-x1<-t or y2-y1<-t or (x2-x1<t and y2-y1<t): continue
            pts=[complex(x1+u*(x2-x1),y1+u*(y2-y1)) for u in np.linspace(0,1,17)]; pts=[e for e in pts if dom(e)]
            if not pts: continue
            pairs+=1; e=pts[len(pts)//2]; g=dist(A,Bx,e,h0)
            if not (g+A['a']<Bx['b'] or g+Bx['a']<A['b']): miss+=1
    # on the real axis: the surface is a graph, 2ε²Σ|c_n h_n|<1
    amp=max([b['amp'] for b in boxes if b['sq'][1]==0]+[cen['amp']])   # includes the central disc
    return dict(hl=hl,hr=hr,Tl=Tl,Th=float(Th),D=D,N=N,r0=r0,n=len(boxes),pairs=pairs,miss=miss,amp=float(amp),fail=len(fail),cen=[cen['a'],cen['b']]),cen
if __name__=='__main__':
    k,K=int(sys.argv[1]),int(sys.argv[2]); Tmin=float(sys.argv[3]); lim=float(sys.argv[4]); out=sys.argv[5]
    hs=grid(Tmin); t0=time.time(); todo=[i for i in range(len(hs)-1)][::-1][k::K]
    done={json.loads(l)['i'] for l in open(out)} if __import__('os').path.exists(out) else set()
    for i in todo:
        if i in done: continue
        if time.time()-t0>lim: break
        st=[(hs[i],hs[i+1])]; parts=[]; t=time.time(); bad=None
        while st:
            a,b=st.pop(); r,c=slab(a,b)
            if r and r['miss']==0 and r['amp']<1: parts.append((r,c)); continue
            if (b-a)<0.08*(hs[i+1]-hs[i]): bad=str(r or c)[:200]; break
            m=(a+b)/2; st+= [(m,b),(a,m)]
        lk=True
        if not bad:       # compare the central boxes of neighbouring h intervals at ε=0
            for (r1,c1),(r2,c2) in zip(parts[:-1],parts[1:]):
                hh=r1['hr']; g=dist(c1,c2,0j,hh); lk&=bool(g+c1['a']<c2['b'] or g+c2['a']<c1['b'])
        o=dict(i=i,of=len(hs)-1,hl=hs[i],hr=hs[i+1],Tl=float(np.arcsinh(2/3/hs[i+1])),ok=bool(not bad and lk),t=round(time.time()-t,1),boxes=sum(r['n'] for r,_ in parts),pairs=sum(r['pairs'] for r,_ in parts),amp=max([r['amp'] for r,_ in parts]+[0]),parts=[r for r,_ in parts],bad=bad)
        open(out,'a').write(json.dumps(o)+'\n'); print({q:o[q] for q in ('i','of','ok','t','boxes','pairs','amp','Tl','bad')},len(parts),flush=True)
