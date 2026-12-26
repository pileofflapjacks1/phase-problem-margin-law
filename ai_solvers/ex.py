import json,glob,sys,numpy as np; import run
J=[json.loads(l) for f in glob.glob('results/extra_[ab]*.jsonl') for l in open(f)]
G={}
for j in J: G.setdefault(j['arm'][:-1],[]).append((j['neff'],np.array(j['r']),j['id']))
for f in glob.glob('results/phaiM*'):
    for l in open(f):
        j=json.loads(l)
        if j['cut']==2.0 and j['arm'] in('calc','random0','random1'): G.setdefault(j['arm'].rstrip('01'),[]).append((j['id'],np.array(j['r']),j['arm']))
C={}
for i in open('mono.txt').read().split():
    for arm,cell,sg,H,F,T,W,n in run.cases(i,'data',2.0):
        w=W**2/(W**2).sum(); C[i,arm]=1/(w**2).sum()
for a in('calc','random'): G[a]=[(C[i,arm],r,i) for i,r,arm in G[a]]
for a,v in G.items():
    n=np.array([x[0] for x in v]); s=np.array([(x[1][:,-1]>.8).mean() for x in v]); b=np.array([x[1].max()>.8 for x in v])
    ids=[x[2] for x in v]; u=sorted(set(ids)); m=np.array([s[[k for k,i in enumerate(ids) if i==q]].mean() for q in u]); rng=np.random.default_rng(0); B=[m[rng.integers(0,len(m),len(m))].mean() for _ in range(4000)]
    print(a,'n',len(v),'crystals',len(u),'neff',np.median(n).round(1),'single %.2f'%s.mean(),np.percentile(B,[2.5,97.5]).round(2),'best %.2f'%b.mean(),'| by neff <28,28-37,37-47,>47:',[(int(k.sum()),round(float(s[k].mean()),2)) for k in(n<28,(n>=28)&(n<37),(n>=37)&(n<47),n>=47) if k.sum()])
