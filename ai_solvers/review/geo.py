import sys,zlib,numpy as np,json
sys.path.insert(0,'.'); import run,extra
D='../data'
old=[json.loads(l) for l in open('../results/dropped_phai_early_runs.jsonl')]; new={(j['id'],j['cut'],j['arm']):j for j in map(json.loads,open('phai.j'))}
K=[(j["id"],j["cut"],j["arm"]) for j in old]; print("cod not in new",sorted({k[0] for k in K if k not in new}),"diff",[k for j,k in zip(old,K) if k in new and not np.array_equal(j["r"],new[k]["r"])])
def mind(cell,sg,X):
    """own: min distance between any two atoms or images in crystal"""
    C=np.array(cell.orth.mat.tolist());best=9
    for n,(R,t) in enumerate(run.ops(sg)):
        Y=X@R.T+t
        for g in np.ndindex(5,5,5):
            d=np.linalg.norm((X[:,None]-Y[None]-(np.array(g)-2)-0)@C.T,axis=-1)
            if n==0 and g==(2,2,2): d[np.arange(len(X)),np.arange(len(X))]=9
            best=min(best,d.min())
    return best
def bonds(cell,sg,X,cut=1.75):
    C=np.array(cell.orth.mat.tolist());same=0;sym=0
    for n,(R,t) in enumerate(run.ops(sg)):
        Y=X@R.T+t
        for g in np.ndindex(5,5,5):
            d=np.linalg.norm((X[:,None]-Y[None]-(np.array(g)-2))@C.T,axis=-1)
            if n==0 and g==(2,2,2): same+=int(((d<cut)&(d>.1)).sum()/2)
            else: sym+=int((d<cut).sum())
    return same,sym
def frags(P):
    n=len(P);lab=list(range(n));D_=np.linalg.norm(P[:,None]-P[None],axis=-1)
    for i in range(n):
        for j in range(n):
            if D_[i,j]<1.75:
                a,b=lab[i],lab[j]; lab=[a if l==b else l for l in lab]
    return sorted([lab.count(l) for l in set(lab)],reverse=True)
mono=open('mono.txt').read().split(); sm=dict(calc=[],random=[],jiggled=[],repacked=[])
for i in mono+open('p1.txt').read().split()+open('tri2.txt').read().split():
    cell,sg,at,u,refl=run.load(D,i); hv=[a for a in at if a[0] not in('H','D')]; X=np.array([x for _,x in hv]); C=np.array(cell.orth.mat.tolist())
    s=bonds(cell,sg,X); o=[]
    for k in(0,1):
        rng=np.random.default_rng([zlib.crc32(i.encode()),k]); Y=np.array([x for _,x in run.random_atoms(cell,sg,[e for e,_ in hv],rng)]); sm['random'].append(mind(cell,sg,Y)); 
        if i in mono:
            for nm,fn in(('jiggled',extra.jiggle),('repacked',extra.repack)):
                rng=np.random.default_rng([zlib.crc32((i+nm).encode()),k]); Y=np.array([x for _,x in fn(cell,sg,hv,rng)]); sm[nm].append(mind(cell,sg,Y))
                if nm=='repacked':
                    f=frags(X@C.T); o.append((bonds(cell,sg,Y)));
                    d0=np.linalg.norm((X[:,None]-X[None])@C.T,axis=-1);d1=np.linalg.norm((Y[:,None]-Y[None])@C.T,axis=-1); o.append(round(abs(d0-d1)[d0<1.75].max(),4))
    sm['calc'].append(mind(cell,sg,X))
    if s[1] or len(frags(X@C.T))>1: print(i,sg.hm,'n',len(X),'bonds in asu/to images',s,'fragments listed',frags(X@C.T),'repacked',o)
for k,v in sm.items(): print(k,len(v),'min dist: min %.3f median %.3f'%(min(v),np.median(v)))
