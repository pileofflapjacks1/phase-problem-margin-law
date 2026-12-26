import json,sys,numpy as np
from collections import defaultdict
D=defaultdict(dict)
for f in sys.argv[1:]:
    for l in open(f): j=json.loads(l); D[j['id'],j['cut']][j['arm']]=np.array(j['r'])
rng=np.random.default_rng(0)
for cut in (2.0,1.2):
    K=[v for k,v in D.items() if k[1]==cut and len(v)==7]
    s=lambda r:(r[:,-1]>.8).mean(); b=lambda r:float(r.max()>.8)
    for nm,fn in(('single',s),('best',b)):
        X=np.array([[fn(v['measured']),fn(v['calc']),(fn(v['random0'])+fn(v['random1']))/2,fn(v['shuffled']),fn(v['flat'])] for v in K]); m=X.mean(0)
        B=np.array([X[rng.integers(0,len(X),len(X))].mean(0) for _ in range(4000)]); q=lambda a:np.nanpercentile(a,[2.5,97.5]).round(2)
        print(cut,nm,len(K),'meas/calc/rand/shuf/flat',m.round(3),'rand/calc',round(m[2]/max(m[1],1e-9),2),q(B[:,2]/np.maximum(B[:,1],1e-9)),'calc-rand',q(B[:,1]-B[:,2]),'calc-meas',round(m[1]-m[0],2),q(B[:,1]-B[:,0]))
