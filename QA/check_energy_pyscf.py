import sys, re, itertools, numpy as np
from pyscf import tools, ao2mo

if len(sys.argv) < 3:
    print("Usage: python3 check_energy_pyscf.py <fcidump_file> <nwchem_output_file>")
    sys.exit(1)

d = tools.fcidump.read(sys.argv[1])
h = d['H1']
n = d['NORB']
eri = ao2mo.restore(1, d['H2'], n)
ec = d['ECORE']

na = (d['NELEC'] + d['MS2']) // 2
nb = (d['NELEC'] - d['MS2']) // 2

def e(A, B):
    E = ec + sum(h[i, i] for i in A) + sum(h[i, i] for i in B)
    for X in (A, B):
        for i in X:
            for j in X:
                E += 0.5 * (eri[i, i, j, j] - eri[i, j, j, i])
    for i in A:
        for j in B:
            E += eri[i, i, j, j]
    return E

best = min(
    (e(A, B), A, B)
    for A in itertools.combinations(range(n), na)
    for B in itertools.combinations(range(n), nb)
)
print('lowest determinant E = %.9f' % best[0], 'alpha', best[1], 'beta', best[2])

# Parse the last 'Total DFT Energy' or 'Total SCF Energy' from the second argument file
ref_energy = None
pattern = re.compile(r'Total (?:DFT|SCF) [Ee]nergy\s*=\s*([+-]?\d+\.\d+(?:[EeDd][+-]?\d+)?)')

with open(sys.argv[2], 'r') as f:
    for line in f:
        match = pattern.search(line)
        if match:
            ref_energy = float(match.group(1).replace('D', 'E').replace('d', 'e'))

if ref_energy is None:
    print(f"Error: Could not find 'Total DFT Energy' or 'Total SCF Energy' in {sys.argv[2]}")
    sys.exit(1)

diff = abs(best[0] - ref_energy)
tol = 1e-7
print('NWChem reference E   = %.9f' % ref_energy)
print('Absolute difference  = %.3e' % diff)

if diff > tol:
    print(f"FAIL: Energy difference ({diff:.3e}) exceeds tolerance ({tol:.1e})")
    sys.exit(1)
else:
    print("PASS: Energies match within tolerance")

