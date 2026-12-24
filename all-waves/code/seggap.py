"""Covers log σ∈[-25.99,-9.25] by 70 intervals (uses segrun.one unchanged, with wider intervals and 7 nodes). python3 seggap.py k K"""
import sys,os,json,segrun as S
A,B_,N=-25.99,-9.25,70; hw=(B_-A)/(2*N); S.SEG=[None]
if __name__=='__main__':
    k,K=int(sys.argv[1]),int(sys.argv[2]); done={json.loads(l)['i'] for l in open('seggap.jsonl')} if os.path.exists('seggap.jsonl') else set()
    for i in range(k*N//K,(k+1)*N//K):
        if i in done: continue
        try: r=S.one(0,7,B_-(2*i+1)*hw,hw=hw*(1+1e-9)); r['i']=i
        except AssertionError as e: r=dict(i=i,ok=False,why=str(e))
        print(r,flush=True); open('seggap.jsonl','a').write(json.dumps(r)+'\n')
