import time,sys; from series import *; import flint
t=time.time(); T=sys.argv[1]; J=int(sys.argv[2]);N=int(sys.argv[3]);d=int(sys.argv[4])
s,b=series(T,J,N,d)
c=[(x[0]+2*sum(x[1:],arb(0))) for x in s[1:]]
tr=[x[0]+2*sum([(-1)**n*x[n] for n in range(1,N+1)],arb(0)) for x in s[1:]]
pickle.dump((T,b.str(d-10,radius=False),[x.str(d-10,radius=False) for x in c],[x.str(d-10,radius=False) for x in tr]),open(f'ser_T{T}_J{J}_N{N}.pkl','wb'))
print(b.str(15),time.time()-t)
y1=arb('4.493409457909064175307880927280326'); 
for j,x in enumerate(c,1):
    r=x*(-1)**j*(arb(T)*y1)**(2*j)/arb.gamma(arb(2*j)); print(j,x.str(18,radius=False),(r/4).str(10,radius=False))
