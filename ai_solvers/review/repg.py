import sys,json,numpy as np,torch
sys.path.insert(0,'..'); import run
G=run.Graph(); D='../data'
new={(j['id'],j['cut'],j['arm']):np.array(j['r']) for j in map(json.loads,open('gra.j'))}
print('H lattice first',G.m.data_gen.H[0][:5].tolist())
os=[]
for i in sys.argv[1:]:
    for arm,cell,sg,H,F,T,W,n in run.cases(i,D,2.0):
        if arm not in('measured','calc','random0','flat'): continue
        F2=np.maximum(F/F.max(),1e-8); g=G.m.data_gen.generate([torch.tensor(cell.parameters,dtype=torch.float32)],Fabs_in=torch.tensor(F2,dtype=torch.float32),H_in=torch.tensor(H,dtype=torch.float32))
        miss=len({tuple(h) for h in H}-{tuple(int(v) for v in h) for h in g.pos.numpy()})
        res=G.m.phasing_from_hkl(torch.tensor(F2,dtype=torch.float32),torch.tensor(H,dtype=torch.float32),torch.tensor(cell.parameters,dtype=torch.float32),10,init_phase='zero')
        d={tuple(int(v) for v in h):p for h,p in zip(res.H.numpy(),(res.phi.numpy()>.5))}
        S=np.array([[-1 if d.get(tuple(h),0) else 1 for h in H.tolist()]]); x=run.rmap(S,T,W,H)[0]
        print(i,arm,'H rows not in graph',miss,'graph nodes',len(g.x),'n',len(H),'authors pipeline zero-start c10 %.3f'%x,'theirs',new[i,2.0,arm][0,-1],flush=True)
