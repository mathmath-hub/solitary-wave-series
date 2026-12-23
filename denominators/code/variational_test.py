r"""Differential polynomials, Euler-Lagrange equations and the formal solitary wave
(polynomials in S, exact rationals). Used by the next programs.
"""
import random,sys
from flint import fmpq as Q, fmpq_poly as P
S=P([0,1]);S2=S*S-S*S*S;Z=P([0])
def add(x,y):return(x[0]+y[0],x[1]+y[1])
def mul(x,y):return(x[0]*y[0]+S2*x[1]*y[1],x[0]*y[1]+x[1]*y[0])
def sc(c,x):return(c*x[0],c*x[1])
def D(x):
    A,B=x;return(B.derivative()*S2+B*(S-Q(3,2)*S*S),A.derivative())
def v(p,x):
    if x==0:return 10**6
    a,b=int(x.p),int(x.q);k=0
    while a%p==0:a//=p;k+=1
    while b%p==0:b//=p;k-=1
    return k
def dadd(a,b,c=1):
    for k,w in b.items():
        a[k]=a.get(k,Q(0))+c*w
        if a[k]==0:del a[k]
    return a
def dD(a):
    r={}
    for k,w in a.items():
        for i in range(len(k)):
            l=list(k);l[i]+=1;dadd(r,{tuple(sorted(l)):w})
    return r
def EL(L):
    r={};mx=max((max(k) for k in L if k),default=0)
    for i in range(mx+1):
        d={}
        for k,w in L.items():
            c=k.count(i)
            if c:l=list(k);l.remove(i);dadd(d,{tuple(l):w*c})
        for _ in range(i):d=dD(d)
        dadd(r,d,(-1)**i)
    return r
def solve(Nr,N): # Γ=Σ ν^{n-1}Γ_n
    G=[None,(S,Z)];der={}
    def dd(n,k):
        if(n,k)not in der:der[n,k]=G[n] if k==0 else D(dd(n,k-1))
        return der[n,k]
    prods={}
    def prod(key,o):
        if(key,o)in prods:return prods[key,o]
        if len(key)==1:r=dd(o+1,key[0])
        else:
            r=(Z,Z)
            for i in range(o+1):r=add(r,mul(dd(i+1,key[0]),prod(key[1:],o-i)))
        prods[key,o]=r;return r
    for n in range(2,N+1):
        r=(Z,Z)
        for i in range(2,n):r=add(r,sc(Q(-3,2),mul(G[i],G[n+1-i])))
        for rr,poly in Nr.items():
            if 1<=rr<=n-1:
                for k,w in poly.items():r=add(r,sc(w,prod(k,n-1-rr)))
        assert r[1]==0 and r[0][1]==0 and r[0][0]==0,(n,r)
        R=r[0];dg=R.degree();co=[Q(0)]*(max(dg,1)+3)
        for m in range(max(dg-1,1),0,-1):
            co[m]=(R[m+1]-((m+1)**2-1)*co[m+1])/(-(Q(2*m-3,2))*(m+2))
        w=P(co);assert D(D((w,Z)))[0]-w+3*S*w==R
        G.append((w,Z))
    return G,dd
def report(name,Nr,p,N):
    G,dd=solve(Nr,N);m=(p-1)//2
    val=lambda n:min(v(p,dd(n,2*j)[0](Q(1))) for j in range(4))
    marg=[val(n)*(m-1)+(n-1) if val(n)<10**5 else None for n in range(1,N+1)]
    lead=[val(1+k*(m-1))+k for k in range(1,99) if 1+k*(m-1)<=N]
    mm=[x for x in marg if x is not None]
    print(f'{name:26s} p={p:2d} (i) smallest margin {min(mm):3d} first violation n={next((i+1 for i,x in enumerate(marg) if x is not None and x<0),None)}  (ii) smallest {min(lead)} first violation k={next((i+1 for i,x in enumerate(lead) if x<1),None)}',flush=True)
def strictval(p,r):
    m=(p-1)//2;return -((r-1)//(m-1)) if r>=1 else 0
def parts(q,tot,mx=99):
    if q==0:
        if tot==0:yield()
        return
    for i in range(min(tot,mx),-1,-1):
        for z in parts(q-1,tot-i,i):yield z+(i,)
def unit(p):
    while 1:
        a=random.randint(-20,20)
        if a%p:return a
def linear(p,N,Nr):
    m=(p-1)//2
    for k in range(2,N+1):
        c=Q(unit(p))*Q(p)**(-1 if k==m else strictval(p,k-1))
        dadd(Nr.setdefault(k-1,{}),{(0,):c,(2*k,):-c})
def variational(p,N,rmax=None):
    Nr={};linear(p,N,Nr)
    for r in range(1,(rmax or N)):
        L={}
        for q in range(3,r//1+4):
            tot=2*(r+3)-2*q
            for a in range(0,1):
                if tot>=0:
                    c=list(parts(q,tot))
                    for k in random.sample(c,min(len(c),2)):dadd(L,{tuple(sorted(k)):Q(unit(p))*Q(p)**strictval(p,r)})
        dadd(Nr.setdefault(r,{}),EL(L))
    return Nr
def nonvar(p,N,which):
    Nr={};linear(p,N,Nr);m=(p-1)//2
    for r in range(1,N):
        c=Q(unit(p))*Q(p)**strictval(p,r)
        if which=='uu_2r':dadd(Nr.setdefault(r,{}),{(0,2*r):c})
        if which=='uu2 integral' and r==1:dadd(Nr.setdefault(1,{}),{(0,2):Q(1)})
        if which=='u3 (Lagrangian)' and r==1:dadd(Nr.setdefault(1,{}),{(0,0,0):Q(1)})
        if which=='uu2+u1^2/2 (Lagrangian)' and r==1:dadd(Nr.setdefault(1,{}),{(0,2):Q(1),(1,1):Q(1,2)})
    return Nr
if __name__=='__main__':
    random.seed(int(sys.argv[2]) if len(sys.argv)>2 else 1)
    p=int(sys.argv[1]);N=int(sys.argv[3]) if len(sys.argv)>3 else 14
    for w in('u3 (Lagrangian)','uu2+u1^2/2 (Lagrangian)','uu2 integral','uu_2r'):report(w,nonvar(p,N,w),p,N)
    report('random Lagrangian',variational(p,N),p,min(N,12))
