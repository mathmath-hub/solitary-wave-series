"""The three parts cover [-9.25,-0.5] except for I=[-4.085,-3.885]; largest upper bound of F."""
import json,ast
r=[json.loads(l) for l in open('seg.jsonl')]; r=[x for x in r if x['ok']]
iv=sorted((x['wc']-x['hw'],x['wc']+x['hw'],x['Fh']) for x in r); assert len(r)==56; print(len(iv),'intervals, ends',iv[0][0],iv[-1][1]); iv+= [(-4.085,-3.885,0)]; iv.sort(); print('cover',iv[0][0]<=-9.25+1e-12,all(a[1]>=b[0]-0 for a,b in zip(iv,iv[1:])),iv[-1][1]>=-1.3)
print('largest upper bound of F',max(x['Fh'] for x in r),sorted((x['Fh'],x['wc']) for x in r)[-3:]); print('λ',max(x['lam'] for x in r),'s',max(x['s'] for x in r),'errF2',max(x['errF2'] for x in r),'interpolation',max(x['interp'] for x in r),'dl',{x['dl'] for x in r}); print('F at the left end',[x['Fend'] for x in r if x['wc']<-9.1])
print([ (a,b) for a,b in zip(iv,iv[1:]) if a[1]<b[0]])
