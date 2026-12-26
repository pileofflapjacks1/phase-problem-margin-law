import sys,json,numpy as np,torch,gemmi
sys.path.insert(0,'.'); import run; G=run.Graph(); D='../data'
P=[[[1,0,0],[0,1,0],[0,0,1]],[[1,0,0],[0,0,1],[0,1,0]],[[0,1,0],[1,0,0],[0,0,1]],[[0,1,0],[0,0,1],[1,0,0]],[[0,0,1],[1,0,0],[0,1,0]],[[0,0,1],[0,1,0],[1,0,0]],[[1,0,0],[0,-1,0],[0,0,-1]],[[1,0,0],[0,0,-1],[0,-1,0]],[[0,1,0],[-1,0,0],[0,0,-1]],[[0,1,0],[0,0,-1],[-1,0,0]],[[0,0,1],[-1,0,0],[0,-1,0]],[[0,0,1],[0,-1,0],[-1,0,0]]]
P=[np.array(p) for p in P]
for i in sys.argv[1:]:
    for arm,cell,sg,H,F,T,W,n in run.cases(i,D,2.0):
        if arm not in('measured','calc','random0','flat'): continue
        o=[]
        for p in P:
            K=H@p; fl=~((K[:,2]>0)|((K[:,2]==0)&((K[:,1]<0)|((K[:,1]==0)&(K[:,0]<0))))); K=np.where(fl[:,None],-K,K)
            A=p.T@np.array(cell.orth.mat.tolist()).T; L=np.linalg.norm(A,axis=1); an=lambda a,b:np.degrees(np.arccos(A[a]@A[b]/L[a]/L[b])); cp=[*L,an(1,2),an(0,2),an(0,1)]
            g=G.m.data_gen.generate([torch.tensor(cp,dtype=torch.float32)],Fabs_in=torch.tensor(np.maximum(F/F.max(),1e-8),dtype=torch.float32),H_in=torch.tensor(K,dtype=torch.float32))
            G.m._phasing_from_graph(g,torch.zeros(len(g.x)),10); d={tuple(int(v) for v in h):q for h,q in zip(g.pos.numpy(),g.prev_phase.numpy().ravel()>0)}
            S=np.array([[-1 if d[tuple(k)] else 1 for k in K.tolist()]]); o.append(run.rmap(S,T,W,H)[0])
        print(json.dumps([i,arm,np.round(o,3).tolist()]),flush=True)
