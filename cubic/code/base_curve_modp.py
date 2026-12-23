"""mod p: base curve u'^2 = u^2 - a u^3 - ... ; H = u^2/2 - J (J from the term u*u^{(p-1)}).
H is a constant of motion, hence a polynomial in u^p. When is it 0?"""
def add(f,g,c,p):
    n=max(len(f),len(g)); f=f+[0]*(n-len(f))
    for i,x in enumerate(g): f[i]=(f[i]+c*x)%p
    return f
def mul(f,g,p):
    if not f or not g: return []
    r=[0]*(len(f)+len(g)-1)
    for i,x in enumerate(f):
        if x:
            for j,y in enumerate(g): r[i+j]=(r[i+j]+x*y)%p
    return r
def der(f,p): return [i*x%p for i,x in enumerate(f)][1:]
def H(P,p):
    P=[c%p for c in P]; h=(p+1)//2; m=(p-1)//2; dP=der(P,p)
    A=[[0,1]]
    for _ in range(m):
        f=A[-1]; d=der(f,p); A.append(add(mul(der(d,p),P,p),mul(d,dP,p),h,p))
    dA=[der(f,p) for f in A]
    ok=not any(add(A[m],[0,1],-1,p))
    def pr(i,j):   # u^(i) u^(j), i+j even
        return mul(A[i//2],A[j//2],p) if i%2==0 else mul(mul(dA[i//2],dA[j//2],p),P,p)
    J=[]
    for i in range(1,m): J=add(J,pr(2*m-i,i),(-1)**(i+1),p)
    J=add(J,pr(m,m),(-1)**(m+1)*h,p)
    R=add([0,0,h],J,-1,p)
    return ok,{i:x for i,x in enumerate(R) if x}
if __name__=="__main__":
    primes=[5,7,11,13,17,19,23,29,31]
    for q in range(2,9):
        P=[0,0,1]+[0]*(q-2)+[-1]
        print("u'^2=u^2-u^%d"%(q+1))
        for p in primes: print("   p=%d"%p,*H(P,p))
    import random
    print("Gardner u^2-a u^3-b u^4")
    for p in primes[:7]:
        for a,b in [(1,1),(1,2),(2,-1),(3,1)]: print("  ",p,a,b,*H([0,0,1,-a,-b],p))
