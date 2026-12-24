"""Extrapolates the constant from the growth of the crest coefficients: c_n (-1)^n (T y1)^{2n}/(4 (2n-1)!) → R (0.00436479 for the solitary wave)"""
import pickle,sys; from mpmath import *
mp.dps=60; y1=findroot(lambda y: tan(y)-y,4.4934)
for f in sys.argv[1:]:
    T,b,c,tr=pickle.load(open(f,'rb')); c=[mpf(x) for x in c]; J=len(c); T=mpf(T)
    r={n:c[n-1]*(-1)**n*(T*y1)**(2*n)/factorial(2*n-1)/4 for n in range(1,J+1)}
    out=[]
    for K in range(2,13,2):
        for n in (J-K-6,J-K):
            s=sum((-1)**(k+K)*mpf(n+k)**K/(factorial(k)*factorial(K-k))*r[n+k] for k in range(K+1)); out.append(nstr(s,8))
    print(f,out)
