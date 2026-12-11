import re, sys, numpy as np
from pyscf import gto, scf, tools
R=1.0977/2
def orbsym(path):
    t=open(path).read()
    m=re.search(r'ORBSYM\s*=\s*([\d,\s]+?)(?:\n|ISYM)',t) or re.search(r'ORBSYM\s*=\s*([\d,\s]+)',t)
    return [int(x) for x in m.group(1).replace('\n',' ').split(',') if x.strip()]
def isym(path):
    return int(re.search(r'ISYM\s*=\s*(\d+)',open(path).read()).group(1))
ok=True
for g in ['c1','cs','ci','c2','c2v','c2h','d2','d2h']:
    mol=gto.M(atom=f'N 0 0 {-R}; N 0 0 {R}',basis='sto-6g',symmetry=g.upper() if g!='c1' else False,verbose=0)
    mf=scf.RHF(mol); mf.conv_tol=1e-12; mf.kernel()
    ref=f'{sys.argv[2]}/ref_{g}.fcidump'
    tools.fcidump.from_scf(mf,ref,molpro_orbsym=True)
    r=orbsym(ref); n=orbsym(f'{sys.argv[1]}/{g}/fcidump_symm_{g}.fcidump')
    # compare multisets inside blocks of degenerate orbital energies
    e=mf.mo_energy; blocks=[]; 
    for i,x in enumerate(e):
        if blocks and abs(x-e[blocks[-1][0]])<1e-6: blocks[-1].append(i)
        else: blocks.append([i])
    same=len(r)==len(n) and all(sorted(r[i] for i in b)==sorted(n[i] for i in b) for b in blocks)
    ok&=same
    print(g, 'PASS' if same else 'FAIL', 'isym nwchem',isym(f'{sys.argv[1]}/{g}/fcidump_symm_{g}.fcidump'), '\n  nwchem',n,'\n  pyscf ',r)
sys.exit(0 if ok else 1)
