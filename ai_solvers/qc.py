import sys,os,glob,tempfile; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','benchmark')); import build,gemmi
ok={}
for d in sys.argv[2:]:
  for f in sorted(glob.glob(d+'/*.cif')):
    i=os.path.basename(f)[:-4]
    if not os.path.exists(f'{d}/{i}.hkl'): continue
    try:
        s=gemmi.read_small_structure(f)
        if max(s.cell.parameters[:3])>10 or s.spacegroup.hm not in('P -1','P 1 21/c 1','P 1 21/n 1','P 1 21/a 1'): continue
        if not {x.element.name for x in s.sites}<=set('CHNOD'): continue
        m=build.build(d,'/tmp/qc_out',i); ok[i]=m['space_group']; print(i,m['space_group'],m['non_h_atoms_in_asymmetric_unit'],m['published_model_R'])
    except Exception as e: print('skip',i,e)
open(sys.argv[1],'w').write('\n'.join(ok))
