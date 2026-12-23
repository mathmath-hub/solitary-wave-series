"""python3 signs.py N : exact coefficients σ_n, f_n for n<=N and their signs (N=80: about 10 s)"""
import sys; from flint import fmpq,fmpq_series,fmpq_poly,ctx
from ser import bern,fact
# α(e²)=Σ, polynomials in S via fmpq_poly; same recursion as ser.py with convolution sums
def run(P):
    N=P+3; Be=bern(2*N+2); T=[fmpq((-1)**n*2**(2*n)*Be[2*n].numerator,Be[2*n].denominator*fact(2*n)) for n in range(N+1)]; b=T
    def d2(a):
        c=a.coeffs(); r=[fmpq(0)]*(len(c)+1)
        for m,x in enumerate(c): r[m]+=m*m*x; r[m+1]-=fmpq(m*(2*m+1),2)*x
        return fmpq_poly(r)
    S=[fmpq_poly([0,fmpq(1,3)])]; D=[[S[0]]]                                       # D[n][j]=∂^{2j}S_n
    ex=lambda n,j:[D[n].append(d2(D[n][-1])) for _ in range(j+1-len(D[n]))]
    U=[]                                                                          # U[m]=Σ_{l} b_l ... helper
    SS=[S[0]*S[0]]; DS=[[SS[0]]]
    for n in range(1,P+1):
        R=fmpq_poly([0])
        # partial square with unknown S_n removed
        sq=sum((S[a]*S[n-a] for a in range(1,n)),fmpq_poly([0]))
        V=[]                                                                      # V[m]= Σ_{a+c+j=m} T_j(S_a ∂^{2j}S_c + ∂^{2j}(S_aS_c)/2) without terms with S_n
        def Vm(m):
            r=fmpq_poly([0])
            for j in range(m+1):
                q=m-j
                if m==n and j==0: s=sq*fmpq(3,2)
                else:
                    s=fmpq_poly([0])
                    for c in range(q+1):
                        ex(c,j); s+=S[q-c]*D[c][j]
                    while len(DS[q])<=j: DS[q].append(d2(DS[q][-1]))
                    s+=DS[q][j]*fmpq(1,2)
                r+=T[j]*s
            return r
        if n==1: Vs=[fmpq(3,2)*SS[0]]
        R=sum((b[n-m]*Vs[m] for m in range(n)),fmpq_poly([0]))+Vm(n)
        for j in range(2,n+2):
            q=n+1-j; ex(q,j); R-=T[j]*(D[q][j]-S[q])
        R=R.coeffs(); top=len(R)-1; u=[fmpq(0)]*top
        for m in range(top-1,0,-1):
            u[m]=R[m+1]/(fmpq(m*(2*m+1),6)-1); R[m]-=fmpq(1-m*m,3)*u[m]
        assert R[1]==0
        S.append(fmpq_poly(u)); D.append([S[n]]); SS.append(sq+2*S[0]*S[n]); DS.append([SS[n]]); Vs.append(None)
        q=Vm_full(n,S,D,DS,T,ex,d2); Vs[n]=q
    return [s(fmpq(1)) for s in S]
def Vm_full(m,S,D,DS,T,ex,d2):
    r=fmpq_poly([0])
    for j in range(m+1):
        q=m-j; s=fmpq_poly([0])
        for c in range(q+1): ex(c,j); s+=S[q-c]*D[c][j]
        while len(DS[q])<=j: DS[q].append(d2(DS[q][-1]))
        r+=T[j]*(s+DS[q][j]*fmpq(1,2))
    return r
if __name__=='__main__':
    P=int(sys.argv[1]); a=run(P); ctx.cap=P+2; t=fmpq_series; al=t([0]+a); B=bern(2*P+4)
    be=t([fmpq(1)]+[fmpq((-1)**n*2**(2*n)*B[2*n].numerator,B[2*n].denominator*fact(2*n)) for n in range(1,P+2)]); F=1/be
    s=(F*((1-2*be*al).log()*fmpq(3,2)).exp()).coeffs(); f=F(al.reversion()).coeffs(); print('sigma',*s[:5]); print('f',*f[:6])
    for nm,c in (('sigma',s),('f',f)):
        c=c[:P+1]; print(nm,'signs from n=0:',''.join('+' if x>0 else '-' for x in c)); n=P
        while n>1 and (c[n]>0)!=(c[n-1]>0): n-=1
        print(nm,'signs alternate from n=%d to n=%d'%(n,P))
