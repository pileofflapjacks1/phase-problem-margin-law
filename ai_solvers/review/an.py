import json,numpy as np,collections
rng=np.random.default_rng(1)
def L(f): 
    D=collections.defaultdict(dict)
    for l in open(f):
        j=json.loads(l);D[j['id'],j['cut']][j['arm']]=np.array(j['r']);SG[j['id']]=j.get('sg')
    return D
SG={}
ph,gr=L('phai.j'),L('gra.j'); mono=set(open('mono.txt').read().split())
def arms(v,fn): return [fn(v['measured']),fn(v['calc']),(fn(v['random0'])+fn(v['random1']))/2,fn(v['shuffled']),fn(v['flat'])]
fs={'single c10':lambda r:(r[:,-1]>.8).mean(),'single c3':lambda r:(r[:,2]>.8).mean(),'zero start c10':lambda r:float(r[0,-1]>.8),'zero start c3':lambda r:float(r[0,2]>.8),'best5 last':lambda r:float(r[:,-1].max()>.8),'any c per start':lambda r:(r.max(1)>.8).mean(),'best50':lambda r:float(r.max()>.8),
 'single r>.9':lambda r:(r[:,-1]>.9).mean(),'single r>.95':lambda r:(r[:,-1]>.95).mean(),'single r>.7':lambda r:(r[:,-1]>.7).mean(),'mean r last':lambda r:r[:,-1].mean()}
for nm,D,sel in(('PhAI',ph,mono),('GraPhAI all',gr,None),('GraPhAI P21/c',gr,mono),('GraPhAI P-1',gr,set(k[0] for k in gr)-mono)):
  for cut in(2.0,1.2):
    print('==',nm,cut)
    for k,f in fs.items():
        X=np.array([arms(v,f) for (i,c),v in D.items() if c==cut and (sel is None or i in sel)]);m=X.mean(0)
        B=np.array([X[rng.integers(0,len(X),len(X))].mean(0) for _ in range(3000)]);q=np.percentile(B[:,2]/B[:,1],[2.5,97.5])
        print('%-16s n%d'%(k,len(X)),m.round(3),'ratio %.2f [%.2f %.2f]'%(m[2]/m[1],*q), 'P(ratio>.5)=%.2f'%(B[:,2]/B[:,1]>.5).mean())
