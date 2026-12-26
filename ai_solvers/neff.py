# added after seeing results: is random harder only because intensity is spread over more reflections?
import sys,json,numpy as np; import run
from collections import defaultdict
D={}
for f in sys.argv[3:]:
    for l in open(f): j=json.loads(l); D[j['id'],j['cut'],j['arm']]=(np.array(j['r'])[:,-1]>.8).mean()
R=[]
for i in open(sys.argv[2]).read().split():
    for arm,cell,sg,H,F,T,W,n in run.cases(i,sys.argv[1],2.0):
        if arm in('calc','random0','random1') and (i,2.0,arm) in D: w=W**2/(W**2).sum(); R.append((arm[:4],1/(w**2).sum(),D[i,2.0,arm]))
c=[r[1:] for r in R if r[0]=='calc']; q=[r[1:] for r in R if r[0]=='rand']; c=np.array(c); q=np.array(q)
print('Neff median calc',np.median(c[:,0]).round(1),'random',np.median(q[:,0]).round(1))
e=np.quantile(np.r_[c[:,0],q[:,0]],[0,.25,.5,.75,1])
for a,b in zip(e[:-1],e[1:]):
    f=lambda x:x[(x[:,0]>=a)&(x[:,0]<=b)]; print('%.0f-%.0f'%(a,b),'calc n=%d %.2f'%(len(f(c)),f(c)[:,1].mean() if len(f(c)) else -1),'random n=%d %.2f'%(len(f(q)),f(q)[:,1].mean() if len(f(q)) else -1))
