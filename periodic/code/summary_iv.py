"""Summary of the logs: checks that the intervals of h cover [0,(2/3)/sinh 1] without gaps and that every condition holds"""
import json,glob,math
P=[]
for f in glob.glob('log_iv/T[12]_*.jsonl'):
    for l in open(f):
        o=json.loads(l)
        if o['ok']: P+=[(p['hl'],p['hr'],p['Th'],p['D'],p['n'],p['pairs'],p['miss'],p['amp'],p['fail'],f[7:9]) for p in o['parts']]
P.sort(); x=0
for p in P:
    assert p[0]<=x*(1+1e-12)+1e-15,('gap',x,p[0]); x=max(x,p[1]); assert p[6]==0 and p[8]==0 and p[7]<1
    assert p[3]>=min(p[2]/4,1)*(1-1e-12)
print('h intervals',len(P),'right end',x,'target',2/3/math.sinh(1),'squares',sum(p[4] for p in P),'central discs',len(P),'pairs compared',sum(p[5] for p in P),'2ε²Σ|c h| max',max(p[7] for p in P))
assert x>=2/3/math.sinh(1)*(1-1e-15)
print('all conditions hold, no gaps')
