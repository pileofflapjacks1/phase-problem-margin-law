import sys,json,numpy as np,collections
sys.path.insert(0,'.'); import run
D='../data'; mono=open('mono.txt').read().split(); al=mono+open('p1.txt').read().split()+open('tri2.txt').read().split()
ph={(j['id'],j['cut'],j['arm']):np.array(j['r']) for j in map(json.loads,open('phai.j'))}; gr={(j['id'],j['cut'],j['arm']):np.array(j['r']) for j in map(json.loads,open('gra.j'))}
def neff(F): w=F**2/(F**2).sum(); return 1/(w**2).sum()
R=[];U=[]
for i in al:
    for arm,cell,sg,H,F,T,W,n in run.cases(i,D,2.0):
        if arm in('calc','random0','random1','measured'):
            ids,ab,_=run.orbit_ids(H,sg); 
            for nm,DD in(('phai',ph),('gra',gr)):
                if (i,2.0,arm) in DD: r=DD[i,2.0,arm]; R.append((nm,i,arm[:6],neff(F),(r[:,-1]>.8).mean(),r.max()>.8,n,len(H)))
for j in map(json.loads,open('extra.j')): r=np.array(j['r']); R.append(('phai',j['id'],j['arm'][:-1],j['neff'],(r[:,-1]>.8).mean(),r.max()>.8,0,0))
json.dump([[str(x) if isinstance(x,str) else float(x) for x in q] for q in R],open('neff.json','w'))
rng=np.random.default_rng(0)
def col(nm,a,k): return np.array([q[k] for q in R if q[0]==nm and q[2]==a])
for nm in('phai','gra'):
    print('==',nm)
    for a in('measur','calc','random','jiggled','repacked'):
        n=col(nm,a,3)
        if not len(n): continue
        s=col(nm,a,4); I=np.array([q[1] for q in R if q[0]==nm and q[2]==a]); m=(n>=28)&(n<37)
        u=sorted(set(I)); B=[]
        for _ in range(3000):
            c=rng.choice(u,len(u)); w=np.array([(c==x).sum() for x in I]); B.append((s*w)[m].sum()/max(w[m].sum(),1e-9) if w[m].sum() else np.nan)
        print(a,len(n),'neff med %.1f'%np.median(n),'single %.3f best %.3f'%(s.mean(),col(nm,a,5).mean()),'28-37:',m.sum(),'crystals',len(set(I[m])),'%.2f'%s[m].mean(),np.nanpercentile(B,[2.5,97.5]).round(2))
    # adjusted diff: linear in log neff + arm, cluster bootstrap
    def fit(a,rows):
        X=np.array([[1,np.log(q[3]),q[2]==a] for q in rows],float); y=np.array([q[4] for q in rows]); return np.linalg.lstsq(X,y,rcond=None)[0]
    for a in('random','jiggled','repacked'):
        rows=[q for q in R if q[0]==nm and q[2] in('calc',a)]
        if not any(q[2]==a for q in rows): continue
        u=sorted({q[1] for q in rows}); g=collections.defaultdict(list); [g[q[1]].append(q) for q in rows]
        B=[fit(a,[q for x in rng.choice(u,len(u)) for q in g[x]])[2] for _ in range(1000)]
        raw=col(nm,a,4).mean()-col(nm,'calc',4).mean()
        print('  ',a,'minus calc raw %.2f, neff-adjusted %.2f'%(raw,fit(a,rows)[2]),np.percentile(B,[2.5,97.5]).round(2))
    # bin table
    for lo,hi in((0,28),(28,37),(37,47),(28,33),(33,37),(25,35),(30,40),(47,999)):
        print('  neff',lo,hi,{a:(int(((col(nm,a,3)>=lo)&(col(nm,a,3)<hi)).sum()),round(float(col(nm,a,4)[(col(nm,a,3)>=lo)&(col(nm,a,3)<hi)].mean()),2)) for a in('calc','random','jiggled','repacked') if ((col(nm,a,3)>=lo)&(col(nm,a,3)<hi)).any()})
