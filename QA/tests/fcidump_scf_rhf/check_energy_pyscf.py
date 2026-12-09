import sys, itertools, numpy as np
from pyscf import tools, ao2mo
d=tools.fcidump.read(sys.argv[1]); h=d['H1']; n=d['NORB']; eri=ao2mo.restore(1,d['H2'],n); ec=d['ECORE']
na=(d['NELEC']+d['MS2'])//2; nb=(d['NELEC']-d['MS2'])//2
def e(A,B):
    E=ec+sum(h[i,i] for i in A)+sum(h[i,i] for i in B)
    for X in (A,B):
        for i in X:
            for j in X: E+=0.5*(eri[i,i,j,j]-eri[i,j,j,i])
    for i in A:
        for j in B: E+=eri[i,i,j,j]
    return E
best=min((e(A,B),A,B) for A in itertools.combinations(range(n),na) for B in itertools.combinations(range(n),nb))
print('lowest determinant E = %.9f'%best[0], 'alpha',best[1],'beta',best[2])
