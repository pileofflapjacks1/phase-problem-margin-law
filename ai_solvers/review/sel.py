# can a success be recognised without the answer? PhAI at 2 A: pick among the 50 by figures that do not use the truth
import sys,json,numpy as np,zlib
sys.path.insert(0,'.'); import run,phai
S=run.PhAI(); D='../data'; out=[]
for i in open('mono.txt').read().split():
    for arm,cell,sg,H,F,T,W,n in run.cases(i,D,2.0):
        if arm not in('measured','calc','random0','flat','shuffled'): continue
        rng=np.random.default_rng([zlib.crc32((i+arm).encode()),20]); s=S(H,F,cell,rng); r=np.array([run.rmap(c,T,W,H) for c in s]).reshape(-1)
        s=s.reshape(50,-1); G=24; O=(1-2*((run.ORIG@H.T)%2)); w=F**2/(F**2).sum()
        sk=[]
        for q in s:
            g=np.zeros((G,)*3,complex); g[tuple((H%G).T)]=F*q; g[tuple((-H%G).T)]=F*q; rho=np.fft.fftn(g).real; sk.append(((rho/rho.std())**3).mean())
        sk=np.array(sk); last=np.arange(9,50,10); C=np.array([[((s[a]*s[b]*w)@O.T).max() for b in last] for a in last])
        con=[(C[k]>.95).sum() for k in range(5)]
        out.append((arm,i,r.max()>.8,r[last][np.argmax(sk[last])]>.8,r[np.argmax(sk)]>.8,r[last][np.argmax(con)]>.8,(r[last]>.8).mean(),max(con)>=2,sk[last].max()))
for a in('measured','calc','random0','flat','shuffled'):
    v=np.array([o[2:8] for o in out if o[0]==a],float); print(a,len(v),'best50 %.2f | skew pick of 5 last %.2f | skew pick of 50 %.2f | consensus pick %.2f | single %.2f | some 2 runs agree %.2f'%tuple(v.mean(0)), 'agree&right',sum(o[7] and o[5] for o in out if o[0]==a),'agree&wrong',sum(o[7] and not o[5] for o in out if o[0]==a),flush=True)
