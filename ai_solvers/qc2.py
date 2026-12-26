import sys,os,glob; import run,build,numpy as np
c=[];t=[]
for f in sorted(glob.glob('data/*.cif')):
    i=os.path.basename(f)[:-4]
    try:
        m=build.build('data',i,i) if 0 else build.build('data','/tmp/qc_out',i)
        cell,sg,at,u,refl=run.load('data',i)
        if not {a[0] for a in at}<=set('CHNOD'): raise ValueError('elements')
        a=max(cell.parameters[:3]); H=np.array(list(refl)); cc=np.corrcoef(np.sqrt(np.maximum(list(refl.values()),0)),abs(run.sf(H,cell,sg,at,[3.5]*len(at))))[0,1]
        (c if sg.number==14 else t).append(i) if a<=10 else 0
        print(i,sg.hm,m['non_h_atoms_in_asymmetric_unit'],round(a,2),round(cc,3),'' if a<=10 else 'too long')
    except Exception as e: print('skip',i,e)
open('selected_mono.txt','w').write('\n'.join(c)); open('selected_tri.txt','w').write('\n'.join(t))
