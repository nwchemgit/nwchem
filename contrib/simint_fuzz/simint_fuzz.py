#!/usr/bin/env python3
"""
Differential fuzzer for the Simint integral dispatch (int:prefer_simint).

For every random test case the same NWChem input is run in three integral
configurations and the results are compared:

  ref     default dispatch (SP / Texas / NW integral codes, no Simint 1e/2e)
  prefer  set int:prefer_simint t          (the code under test)
  ci      set int:cando_txs f / cando_nw f (the existing "CI Simint" mode:
                                            Simint 2e, NWChem hf1sp 1e)

What is compared:
  * the total energy (SCF / DFT / MP2 / RI-MP2): prefer vs ref must agree to
    max(5e-9, 3e-10 * sum of nuclear charges) Eh, see "Accuracy" below,
  * the analytic energy gradient (when the case asks for one): 3e-6 Eh/bohr
    (printed with 6 decimals), vibrational frequencies for the `hess` kind
    (0.05 cm-1),
  * ref-vs-ci and prefer-vs-ci are recorded for triage only: `ci` carries the
    hf1sp 1e error and every pre-existing limitation of the Simint-only mode
    (it legitimately fails for SP shells, g functions, Hessians...).
Only prefer-vs-ref decides the verdict.  Random geometries can have
near-degenerate SCF solutions: when prefer and ref differ by more than 1e-6
both are rerun with a core-Hamiltonian guess and the case is accepted if some
(prefer, ref) pair agrees (the Hamiltonians are then identical and only the
SCF state differed); a real integral bug moves every prefer energy.  A
prefer run that fails to converge where ref needed >40 iterations is
reported as chaotic SCF, not as a failure.

Accuracy: NWChem's hf1sp nuclear-attraction integrals are only good to
~3e-11 per element (https://github.com/jeffhammond/nwchem/issues/9, see
src/NWints/simint/simint.txt), so energies from `ref`/`ci` carry ~1e-10 Eh
of noise that `prefer` does not, growing with the nuclear charge.  Anything
that fails is a real discrepancy and is reported with the reproducing input
file kept on disk.

Usage:
    simint_fuzz.py --nwchem /path/to/nwchem -n 200 --seed 1 --jobs 4 \
        --cpus 16-23 --out fuzzdir [--kinds lib,synth,bq,...]
    simint_fuzz.py --nwchem /path/to/nwchem --replay fuzzdir/case0042
                                       # rerun one saved case, same verdict logic

Each case leaves fuzzdir/caseNNNN/{ref,prefer,ci}/fuzz.{nw,out,err} and a
result.json (verdict, notes, parsed energies/gradients).  Failing cases keep
all their files; passing ones keep only the .nw/.out (set SIMINT_FUZZ_KEEP=1
to keep everything).  See README.md in this directory.

Exit status 0 = every case agreed, 1 = at least one disagreement,
2 = a configuration crashed where `ref` did not.
Requires mpirun (Open MPI style, uses --bind-to) on PATH; taskset (Linux) only
if --cpus is given.
Only the python standard library is needed.
"""
import argparse, concurrent.futures as cf, json, math, os, random, re
import shutil, signal, sys, time

# ----------------------------------------------------------------------------
# chemistry data
# ----------------------------------------------------------------------------
Z = {'H': 1, 'He': 2, 'Li': 3, 'Be': 4, 'B': 5, 'C': 6, 'N': 7, 'O': 8,
     'F': 9, 'Ne': 10, 'Na': 11, 'Mg': 12, 'Al': 13, 'Si': 14, 'P': 15,
     'S': 16, 'Cl': 17, 'Ar': 18, 'Br': 35, 'I': 53}
LIGHT = ['H', 'He', 'Li', 'Be', 'B', 'C', 'N', 'O', 'F', 'Ne']
# (library name, has SP shells, max angular momentum for the elements used)
# cc-pVQZ contains g on C..Ne: needs SIMINT_MAXAM>=4 or it falls back
LIBS = [
    ('sto-3g', True, 1), ('3-21g', True, 1), ('6-31g', True, 1),
    ('6-31g*', True, 2), ('6-31g**', True, 2), ('6-311g**', True, 2),
    ('cc-pvdz', False, 2), ('aug-cc-pvdz', False, 2), ('cc-pvtz', False, 3),
    ('def2-svp', False, 2), ('def2-tzvp', False, 3), ('cc-pvqz', False, 4),
    ('ahlrichs_pvdz', False, 2), ('dzvp_dft_orbital', False, 2),
]
# cheap sets for the heavier method types
LIBS_SMALL = [l for l in LIBS if l[0] in
              ('sto-3g', '3-21g', '6-31g', '6-31g*', 'cc-pvdz', 'def2-svp')]


def rnd_geometry(rng, natoms, rmin=0.9, rmax=3.2):
    """random geometry in Angstrom with every pair >= rmin apart"""
    pts = []
    tries = 0
    while len(pts) < natoms:
        tries += 1
        if tries > 10000:
            raise RuntimeError('cannot place atoms')
        if not pts:
            pts.append((0.0, 0.0, 0.0))
            continue
        base = rng.choice(pts)
        r = rng.uniform(rmin, rmax)
        u = [rng.gauss(0, 1) for _ in range(3)]
        n = math.sqrt(sum(x * x for x in u))
        p = tuple(base[i] + r * u[i] / n for i in range(3))
        if all(math.dist(p, q) >= rmin for q in pts):
            pts.append(p)
    return pts


S_ATOMS = ['H', 'He', 'Li', 'Be', 'Ne']   # nondegenerate (1S/2S) ground states


def pick_atoms(rng, natoms, pool=LIGHT, maxz=None):
    """single atoms are restricted to S-state atoms: a closed-shell/UHF
    calculation on e.g. F+ or C has degenerate p occupations and different
    integral codes may legitimately converge to different states."""
    if natoms == 1:
        pool = [a for a in pool if a in S_ATOMS] or S_ATOMS
    return [rng.choice(pool) for _ in range(natoms)]


def charge_mult(rng, atoms, open_shell):
    if len(atoms) == 1:
        return 0, (1 if Z[atoms[0]] % 2 == 0 else 2)
    ne = sum(Z[a] for a in atoms)
    ch = rng.choice([0, 0, 0, 1, -1]) if len(atoms) > 1 else 0
    ne -= ch
    if ne <= 0:
        ch, ne = 0, sum(Z[a] for a in atoms)
    if open_shell:
        mult = 1 if ne % 2 == 1 else 2   # forces odd electron count -> doublet
        if ne % 2 == 0:
            mult = 3
        else:
            mult = 2
    else:
        if ne % 2:                      # make it closed shell by charging
            ch += 1
        mult = 1
    return ch, mult


def geom_block(atoms, pts, sym='noautosym', ghost=None):
    lines = ['geometry units angstrom %s' % sym]
    for i, (a, p) in enumerate(zip(atoms, pts)):
        nm = ('bq' + a) if ghost and i in ghost else a
        lines.append('  %-4s %.10f %.10f %.10f' % (nm, p[0], p[1], p[2]))
    lines.append('end')
    return '\n'.join(lines)


def ladder(rng, l, n):
    """n even-tempered exponents (ratio 1.8-6) for angular momentum l; keeps
    the random basis well conditioned (near-duplicate exponents make the
    overlap matrix singular and amplify integral noise to ~1e-5 Eh)."""
    lo, hi = {0: (0.04, 2500.0), 1: (0.06, 150.0), 2: (0.12, 30.0),
              3: (0.25, 12.0)}[l]
    ratio = rng.uniform(1.8, 6.0)
    top = math.exp(rng.uniform(math.log(lo * ratio ** (n - 1)),
                               math.log(max(hi, lo * ratio ** (n - 1) * 1.01))))
    return [top / ratio ** i for i in range(n)]


def synth_basis(rng, atoms, maxl):
    """explicit random basis: segmented contractions, a general contraction
    (two coefficient columns on the same primitives) and uncontracted shells"""
    out = ['basis "ao basis" %s' % rng.choice(['spherical', 'cartesian'])]
    for a in sorted(set(atoms)):
        heavy = a not in ('H', 'He')
        for l in range(0, maxl + 1):
            if l == 0:
                n = rng.randint(4, 8) if heavy else rng.randint(3, 5)
            elif l == 1:
                if not heavy and not rng.random() < .8:
                    continue
                n = rng.randint(3, 5) if heavy else rng.randint(1, 2)
            else:
                if rng.random() < .35:
                    continue
                n = rng.randint(1, 3)
            ex = ladder(rng, l, n)
            ncontr = min(n - 1, rng.randint(2, 4)) if n > 2 else 0
            shells = []
            if ncontr >= 2:      # tightest ncontr primitives contracted
                gen = rng.choice([1, 1, 2]) if l <= 1 else 1
                cols = [[rng.uniform(0.1, 1.0) * rng.choice([1, 1, 1, -1])
                         for _ in range(ncontr)] for _ in range(gen)]
                shells.append((ex[:ncontr], cols))
                rest = ex[ncontr:]
            else:
                rest = ex
            for e in rest:
                shells.append(([e], [[1.0]]))
            for exps, cols in shells:
                out.append('%s %s' % (a, 'SPDFG'[l]))
                for k, e in enumerate(exps):
                    out.append('  %.8f ' % e +
                               ' '.join('%.8f' % c[k] for c in cols))
    out.append('end')
    return '\n'.join(out)


def lib_basis(libname, atoms, sph, extra=''):
    return ('basis "ao basis" %s\n  * library %s\nend' %
            ('spherical' if sph else 'cartesian', libname))


# ----------------------------------------------------------------------------
# case generators.  Each returns a dict: title, body (nwchem input after the
# int-flag header), task kind, expected parse targets
# ----------------------------------------------------------------------------
def gen_case(rng, kind):
    c = {'kind': kind}
    if kind == 'lib':
        natoms = rng.randint(1, 3)
        atoms = pick_atoms(rng, natoms)
        lib = rng.choice(LIBS if natoms <= 2 else LIBS_SMALL)
        sph = rng.random() < 0.6
        pts = rnd_geometry(rng, natoms) if natoms > 1 else [(0, 0, 0)]
        open_shell = rng.random() < 0.3
        ch, mult = charge_mult(rng, atoms, open_shell)
        method = rng.choice(['scf', 'scf', 'dft', 'mp2'] if not open_shell
                            else ['scf', 'dft'])
        grad = rng.random() < 0.6 and method != 'mp2'
        body = [geom_block(atoms, pts, rng.choice(['noautosym', 'autosym'])
                           if natoms == 1 else 'noautosym'),
                lib_basis(lib[0], atoms, sph)]
        c['desc'] = '%s %s %s %s ch=%d m=%d' % (method, lib[0], 'sph' if sph
                                                  else 'cart', ' '.join(atoms),
                                                  ch, mult)
    elif kind == 'synth':
        natoms = rng.randint(1, 3)
        atoms = pick_atoms(rng, natoms)
        pts = rnd_geometry(rng, natoms) if natoms > 1 else [(0, 0, 0)]
        open_shell = rng.random() < 0.25
        ch, mult = charge_mult(rng, atoms, open_shell)
        method = rng.choice(['scf', 'dft'])
        grad = rng.random() < 0.7
        maxl = rng.choice([1, 2, 3, 3])   # up to f (Simint MAXAM=3 build)
        body = [geom_block(atoms, pts), synth_basis(rng, atoms, maxl)]
        c['desc'] = 'synth maxl=%d %s %s ch=%d m=%d' % (maxl, method,
                                                         ' '.join(atoms), ch, mult)
    elif kind == 'roos':
        # general contractions (ANO/Roos): each contracted function is a
        # separate segmented Simint shell, results are reassembled
        natoms = rng.randint(1, 3)
        atoms = pick_atoms(rng, natoms)
        lib = rng.choice(['"Roos Augmented Double Zeta ANO"',
                          '"Roos Augmented Double Zeta ANO"',
                          '"Roos Augmented Triple Zeta ANO"'])
        if natoms == 3:
            lib = '"Roos Augmented Double Zeta ANO"'
        pts = rnd_geometry(rng, natoms) if natoms > 1 else [(0, 0, 0)]
        open_shell = rng.random() < 0.25
        ch, mult = charge_mult(rng, atoms, open_shell)
        method = rng.choice(['scf', 'dft'])
        grad = rng.random() < 0.7
        body = [geom_block(atoms, pts), lib_basis(lib, atoms, True)]
        c['desc'] = 'roos %s %s %s ch=%d m=%d' % (method, lib.strip('"'),
                                                   ' '.join(atoms), ch, mult)
    elif kind == 'gfunc':
        # basis beyond Simint's MAXAM: must fall back, never crash
        natoms = rng.randint(1, 2)
        atoms = [rng.choice(['C', 'N', 'O', 'F', 'Ne']) for _ in range(natoms)] if natoms > 1 else ['Ne']
        pts = rnd_geometry(rng, natoms) if natoms > 1 else [(0, 0, 0)]
        ch, mult = charge_mult(rng, atoms, False)
        method, grad = 'scf', rng.random() < 0.5
        body = [geom_block(atoms, pts), lib_basis('cc-pvqz', atoms, True)]
        c['desc'] = 'gfunc cc-pvqz %s' % ' '.join(atoms)
    elif kind == 'mixed':
        # first atom in a Simint-capable basis, second in one it cannot do
        # (SP shells): exercises per-shell-quartet fallback inside one run
        a0 = rng.choice(['C', 'N', 'O'])
        atoms = [a0, rng.choice([x for x in ['H', 'C', 'N', 'O'] if x != a0])]
        pts = rnd_geometry(rng, 2)
        ch, mult = charge_mult(rng, atoms, False)
        method, grad = rng.choice(['scf', 'dft']), rng.random() < 0.5
        a, b = atoms
        sph = rng.random() < .5
        b1 = rng.choice(['cc-pvdz', 'def2-svp'])
        b2 = rng.choice(['6-31g', '3-21g', 'sto-3g'])
        body = [geom_block(atoms, pts),
                'basis "ao basis" %s\n  %s library %s\n  %s library %s\nend' % (
                    'spherical' if sph else 'cartesian', a, b1, b, b2)]
        c['desc'] = 'mixed %s:%s %s:%s' % (a, b1, b, b2)
    elif kind == 'gradmix':
        # gradients with bases that mix shells Simint can and cannot do
        # (SP shells, d/f polarisation, g): the per-quartet dispatch and the
        # blocked-derivative unpacking must follow the code that ran
        natoms = rng.randint(2, 3)
        atoms = pick_atoms(rng, natoms, ['H', 'C', 'N', 'O', 'F'])
        pts = rnd_geometry(rng, natoms, 1.0, 3.0)
        ch, mult = charge_mult(rng, atoms, False)
        lib = rng.choice(['6-31g*', '6-31g**', '6-311g**', '3-21g*', 'cc-pvqz',
                          'def2-qzvp'])
        sph = rng.random() < .5
        method, grad = rng.choice(['scf', 'dft']), True
        body = [geom_block(atoms, pts), lib_basis(lib, atoms, sph)]
        c['desc'] = 'gradmix %s %s %s' % (lib, 'sph' if sph else 'cart', ' '.join(atoms))
    elif kind == 'hess':
        # second derivatives are NOT done by Simint; with prefer they must
        # keep working through the NWChem/Texas code
        natoms = rng.randint(2, 3)
        atoms = pick_atoms(rng, natoms, ['H', 'C', 'N', 'O', 'F'])
        pts = rnd_geometry(rng, natoms, 1.0, 2.0)
        ch, mult = charge_mult(rng, atoms, False)
        lib = rng.choice(['cc-pvdz', '6-31g*', 'def2-svp'])
        method, grad = 'scf', False
        c['freq'] = True
        body = [geom_block(atoms, pts), lib_basis(lib, atoms, True)]
        c['desc'] = 'hess %s %s' % (lib, ' '.join(atoms))
    elif kind == 'cdfit':
        natoms = rng.randint(1, 2)
        atoms = pick_atoms(rng, natoms, ['H', 'C', 'N', 'O', 'F'])
        pts = rnd_geometry(rng, natoms) if natoms > 1 else [(0, 0, 0)]
        ch, mult = charge_mult(rng, atoms, False)
        method, grad = 'dft', rng.random() < 0.6
        sph = rng.random() < .6
        body = [geom_block(atoms, pts), lib_basis('cc-pvdz', atoms, sph),
                'basis "cd basis"\n  * library "Ahlrichs Coulomb Fitting"\nend']
        c['desc'] = 'cdfit %s' % ' '.join(atoms)
    elif kind == 'rimp2':
        natoms = rng.randint(1, 2)
        atoms = pick_atoms(rng, natoms, ['H', 'C', 'N', 'O', 'F'])
        pts = rnd_geometry(rng, natoms) if natoms > 1 else [(0, 0, 0)]
        ch, mult = charge_mult(rng, atoms, False)
        method, grad = 'rimp2', False
        body = [geom_block(atoms, pts), lib_basis('cc-pvdz', atoms, True),
                'basis "ri-mp2 basis"\n  * library "cc-pvdz-ri"\nend']
        c['desc'] = 'rimp2 %s' % ' '.join(atoms)
    elif kind == 'bq':
        natoms = rng.randint(1, 2)
        atoms = pick_atoms(rng, natoms, ['H', 'C', 'N', 'O'])
        pts = rnd_geometry(rng, natoms) if natoms > 1 else [(0, 0, 0)]
        ch, mult = charge_mult(rng, atoms, False)
        nq = rng.randint(1, 4)
        qs = []
        for _ in range(nq):
            p = [rng.uniform(-4, 4) for _ in range(3)]
            if all(math.dist(p, q) > 1.2 for q in pts):
                qs.append((rng.uniform(-1, 1), p))
        sph = rng.random() < .5
        bqb = ['bq units angstrom'] + ['  %.8f %.8f %.8f %.6f' % (p[0], p[1], p[2], q)
                                        for q, p in qs] + ['end']
        method, grad = rng.choice(['scf', 'dft']), rng.random() < .5
        lib = rng.choice(['cc-pvdz', 'def2-svp', '6-31g*', 'cc-pvtz'])
        body = [geom_block(atoms, pts), '\n'.join(bqb), lib_basis(lib, atoms, sph)]
        c['desc'] = 'bq(%d) %s %s' % (len(qs), lib, ' '.join(atoms))
    elif kind == 'ghost':
        # ghost basis function centres (bq<elem> atoms): no nuclear charge
        natoms = rng.randint(2, 3)
        atoms = pick_atoms(rng, natoms, ['H', 'C', 'N', 'O'])
        pts = rnd_geometry(rng, natoms)
        ghost = {rng.randrange(natoms)}
        if len(ghost) == natoms:
            ghost = {0}
        real = [a for i, a in enumerate(atoms) if i not in ghost]
        ch, mult = charge_mult(rng, real, False)
        sph = rng.random() < .5
        lib = rng.choice(['cc-pvdz', 'def2-svp', 'cc-pvtz'])
        method, grad = 'scf', False
        body = [geom_block(atoms, pts, ghost=ghost), lib_basis(lib, atoms, sph)]
        c['desc'] = 'ghost %s %s' % (lib, ' '.join(atoms))
    elif kind == 'cosmo':
        natoms = rng.randint(1, 3)
        atoms = pick_atoms(rng, natoms, ['H', 'C', 'N', 'O', 'F'])
        pts = rnd_geometry(rng, natoms) if natoms > 1 else [(0, 0, 0)]
        ch, mult = charge_mult(rng, atoms, False)
        method, grad = rng.choice(['scf', 'dft']), False
        sph = rng.random() < .5
        lib = rng.choice(['cc-pvdz', 'def2-svp', '6-31g*'])
        body = [geom_block(atoms, pts), lib_basis(lib, atoms, sph),
                'cosmo\n  dielec 78.4\n  minbem 2\n  maxbem 3\nend']
        c['desc'] = 'cosmo %s %s' % (lib, ' '.join(atoms))
    elif kind == 'relativ':
        # Douglas-Kroll / X2C: relativistic 1e + 2e dispatch must not use
        # Simint for the relativistic pieces
        natoms = rng.randint(1, 2)
        atoms = pick_atoms(rng, natoms, ['H', 'C', 'N', 'O', 'F'])
        pts = rnd_geometry(rng, natoms) if natoms > 1 else [(0, 0, 0)]
        ch, mult = charge_mult(rng, atoms, False)
        method, grad = 'scf', False
        body = [geom_block(atoms, pts), lib_basis('cc-pvdz-dk', atoms, True),
                'relativistic\n  douglas-kroll fpp\nend']
        c['desc'] = 'dk %s' % ' '.join(atoms)
    elif kind == 'ecp':
        # ECP centres: ecp integrals stay in NWChem, 2e/1e rest may use Simint
        atoms = ['Br', 'H'] if rng.random() < .5 else ['I', 'H']
        pts = rnd_geometry(rng, 2, rmin=1.4, rmax=2.2)
        ch, mult = 0, 1
        method, grad = 'scf', rng.random() < .5
        body = [geom_block(atoms, pts),
                'basis "ao basis" spherical\n  %s library lanl2dz_ecp\n'
                '  H library 6-31g\nend\necp\n  %s library lanl2dz_ecp\nend' % (
                    atoms[0], atoms[0])]
        c['desc'] = 'ecp %s' % atoms[0]
    else:
        raise ValueError(kind)
    c['ch'], c['mult'], c['method'], c['grad'] = ch, mult, method, grad

    c['body'] = body
    return c


def render(c, flags, rng_seed_text=''):
    """flags: list of 'set int:...' directives placed before the start line"""
    ch, mult, method = c['ch'], c['mult'], c['method']
    o = []
    o += flags
    o.append('start fuzz\nmemory 600 mb\nprint low')
    o.append('charge %d' % ch)
    o += c['body']
    scfblk = 'scf\n  %s\n  thresh 1e-9\n  tol2e 1e-14\n  maxiter 200\nend'
    if method in ('scf', 'rimp2', 'mp2'):
        if mult == 1:
            o.append(scfblk % 'rhf')
        else:                      # open shell: UHF with nopen = mult-1
            o.append(scfblk % ('uhf\n  nopen %d' % (mult - 1)))
    elif method == 'dft':
        o.append('dft\n  xc pbe0\n  %s\n  convergence energy 1e-10 density 1e-8\n'
                 '  grid fine\n  tolerances tight\n  iterations 200\nend' %
                 ('mult %d' % mult if mult > 1 else ''))
    if c.get('freq'):
        o.append('task scf freq')
    elif method == 'scf':
        o.append('task scf energy' + ('' if not c['grad'] else '\ntask scf gradient'))
    elif method == 'dft':
        o.append('task dft energy' + ('' if not c['grad'] else '\ntask dft gradient'))
    elif method == 'mp2':
        o.append('mp2\n  freeze 0\nend\ntask mp2 energy')
    elif method == 'rimp2':
        o.append('task rimp2 energy')
    return '\n'.join(o) + '\n'


CONFIGS = {
    'ref': [],
    'prefer': ['set int:prefer_simint t'],
    'ci': ['set int:cando_txs f', 'set int:cando_nw f'],
}

# ----------------------------------------------------------------------------
# running and parsing
# ----------------------------------------------------------------------------
ENERGY_RE = re.compile(
    r'^\s*(?:Total (?:SCF|DFT|MP2|RIMP2)|Total MP2) energy\s*=\s*(-?\d+\.\d+)', re.M)
RIMP2_RE = re.compile(r'Total RI-MP2 energy\s+(-?\d+\.\d+)')
GRAD_RE = re.compile(r'ENERGY GRADIENTS\s*\n.*\n(.*\n)*?\s*\n', re.M)


def parse_out(txt):
    e = ENERGY_RE.findall(txt)
    e2 = RIMP2_RE.findall(txt)
    res = {}
    its = [int(x) for x in re.findall(r'^ d=.*?(?:diis|nodiis)\s+(\d+)\s', txt, re.M)]
    if its:
        res['iters'] = max(its)
    if e:
        res['E'] = [float(x) for x in e][-1]
    if e2:
        res['E'] = float(e2[-1])
    fr = re.findall(r'P\.Frequency\s+((?:-?\d+\.\d+\s*)+)', txt)
    if fr:
        res['F'] = [float(x) for line in fr for x in line.split()]
    # last gradient table
    idx = txt.rfind('ENERGY GRADIENTS')
    if idx >= 0:
        g = []
        for ln in txt[idx:].splitlines()[3:]:
            f = ln.split()
            if len(f) >= 8 and f[0].isdigit():
                try:
                    g += [float(x) for x in f[-3:]]
                except ValueError:       # Fortran overflow field '*****'
                    res['Gbad'] = True
                    g += [float('nan')] * 3
            elif g:
                break
        if g:
            res['G'] = g
    return res


def spawn_wait(cmd, env, outpath, errpath, timeout):
    """Run cmd with os.posix_spawn, stdout and stderr redirected to files.
    (posix_spawn cannot change directory; mpirun --wdir does that.)  Returns the exit
    status, or -9 if the timeout expired and the child had to be stopped."""
    flags = os.O_WRONLY | os.O_CREAT | os.O_TRUNC
    actions = [(os.POSIX_SPAWN_OPEN, 0, os.devnull, os.O_RDONLY, 0),
               (os.POSIX_SPAWN_OPEN, 1, outpath, flags, 0o644),
               (os.POSIX_SPAWN_OPEN, 2, errpath, flags, 0o644)]
    pid = os.posix_spawn(cmd[0], cmd, env, file_actions=actions)
    t0 = time.time()
    while True:
        wpid, status = os.waitpid(pid, os.WNOHANG)
        if wpid:
            return os.waitstatus_to_exitcode(status)
        if time.time() - t0 > timeout:
            os.kill(pid, signal.SIGTERM)
            time.sleep(5)
            if not os.waitpid(pid, os.WNOHANG)[0]:
                os.kill(pid, signal.SIGKILL)
                os.waitpid(pid, 0)
            return -9
        time.sleep(0.05)


MPIRUN = TASKSET = None


def check_args(nwchem, cpus, np_):
    global MPIRUN, TASKSET
    MPIRUN = shutil.which('mpirun')
    if not MPIRUN:
        sys.exit('simint_fuzz: mpirun not found on PATH')
    if cpus is not None:
        TASKSET = shutil.which('taskset')
        if not TASKSET:
            sys.exit('simint_fuzz: --cpus needs taskset (Linux); omit --cpus')
    if not (os.path.isfile(nwchem) and os.access(nwchem, os.X_OK)):
        sys.exit('simint_fuzz: --nwchem is not an executable file: ' + nwchem)
    if np_ < 1:
        sys.exit('simint_fuzz: --np must be at least 1')
    if cpus is not None and not re.fullmatch(r'\d+(-\d+)?(,\d+(-\d+)?)*', cpus):
        sys.exit('simint_fuzz: --cpus must be a cpu list such as 0-3,8')


def run_one(nwchem, cpus, d, name, text, np_, timeout):
    os.makedirs(d, exist_ok=True)
    inp = os.path.join(d, name + '.nw')
    with open(inp, 'w') as fh:
        fh.write(text)
    cmd = [MPIRUN, '--bind-to', 'none', '--wdir', d, '-n', str(np_), nwchem, inp]
    if cpus:
        cmd = [TASKSET, '-c', cpus] + cmd
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    outpath = os.path.join(d, name + '.out')
    errpath = os.path.join(d, name + '.err')
    t0 = time.time()
    rc = spawn_wait(cmd, env, outpath, errpath, timeout)
    with open(outpath, errors='replace') as fh:
        out = fh.read()
    with open(errpath, errors='replace') as fh:
        err = fh.read() if rc != -9 else 'timeout'
    res = parse_out(out)
    res['rc'] = rc
    res['t'] = time.time() - t0
    if rc != 0:
        m = re.findall(r'(?:Last System Error Message from Task.*|.*\bnwchem\b.*ERR.*|'
                       r'.*[Ee]rror.*)', out + err)
        res['err'] = (m[0] if m else err[-200:]).strip()[:200]
    return res


def case_text(c, cfg):
    """input text for configuration cfg: saved text when replaying a case"""
    if 'texts' in c:
        return c['texts'][cfg]
    return render(c, CONFIGS[cfg])


def one_case(args):
    (nwchem, cpus, outdir, idx, c, np_, tolE, tolG, timeout) = args
    # hf1sp's error grows with the nuclear charge (see header): scale tolE
    sumZ = sum(Z[t] for t in c['desc'].split() if t in Z)
    tolE = max(tolE, 5e-9, 3e-10 * sumZ)
    d = os.path.join(outdir, c.get('dirname', 'case%04d' % idx))
    res = {}
    for cfg in CONFIGS:
        # scratch dir per run so that movecs/db files cannot be shared
        sub = os.path.join(d, cfg)
        res[cfg] = run_one(nwchem, cpus, sub, 'fuzz', case_text(c, cfg), np_, timeout)
    verdict, notes = 'ok', []
    r, p, ci = res['ref'], res['prefer'], res['ci']
    if r['rc'] != 0 and p['rc'] != 0 and ci['rc'] != 0:
        verdict = 'skip'          # case itself unconvergeable / invalid input
        notes.append('all failed: ' + r.get('err', ''))
    else:
        for cfg in ('prefer', 'ci'):
            if res[cfg]['rc'] != 0 and r['rc'] == 0:
                chaotic = ('convergence criteria' in res[cfg].get('err', '')
                           and r.get('iters', 0) > 40)
                if chaotic:
                    # ref itself needed >40 iterations: stretched/degenerate
                    # random geometry, SCF path is chaotic, not an integral bug
                    notes.append('chaotic SCF (ref %d iterations)' % r['iters'])
                elif cfg == 'prefer':
                    verdict = 'CRASH'
                # `ci` turns the other integral codes off, so it legitimately
                # fails for what Simint cannot do (SP shells, g functions...)
                notes.append('%s failed, ref ok: %s' % (cfg, res[cfg].get('err')))
            elif res[cfg]['rc'] == 0 and r['rc'] != 0:
                notes.append('%s ok, ref failed (not a regression)' % cfg)
        if verdict == 'ok' and p['rc'] == 0 and r['rc'] == 0:
            for a, b in (('prefer', 'ref'), ('prefer', 'ci'), ('ci', 'ref')):
                ra, rb = res[a], res[b]
                if rb['rc'] or ra['rc']:
                    continue
                # Only prefer-vs-ref decides the verdict.  The other two
                # pairs are recorded for triage: `ci` carries the hf1sp 1e
                # error (and any pre-existing Simint-only-mode problem), and
                # for stretched/degenerate random geometries it may land in
                # a different SCF state than ref/prefer.
                judge = (a, b) == ('prefer', 'ref')
                if 'E' in ra and 'E' in rb:
                    dE = abs(ra['E'] - rb['E'])
                    notes.append('dE(%s-%s)=%.2e' % (a, b, dE))
                    # prefer-vs-ci differ only in the 1e routines: same tolerance
                    if dE > tolE and judge:
                        verdict = 'MISMATCH'
                elif ('E' in ra) != ('E' in rb) and judge:
                    verdict = 'MISMATCH'
                    notes.append('energy missing in one config')
                if 'F' in ra and 'F' in rb:
                    dF = max(abs(x - y) for x, y in zip(ra['F'], rb['F']))
                    notes.append('dF(%s-%s)=%.1e' % (a, b, dF))
                    if (dF > 0.05 or len(ra['F']) != len(rb['F'])) and judge:
                        verdict = 'MISMATCH'
                if 'G' in ra and 'G' in rb:
                    dG = max(abs(x - y) for x, y in zip(ra['G'], rb['G']))
                    notes.append('dG(%s-%s)=%.1e' % (a, b, dG))
                    if (not (dG <= tolG) or len(ra['G']) != len(rb['G'])) and judge:
                        verdict = 'MISMATCH'
    if verdict == 'MISMATCH' and r['rc'] == 0 and p['rc'] == 0 and \
            abs(r.get('E', 0) - p.get('E', 0)) > 1e-6:
        # Different SCF solutions (ill-conditioned random basis, atomic
        # guess landing in another state)?  Redo both with a core-Hamiltonian
        # guess, which does not go through the atomic-SCF guess: if the two
        # then agree it was the guess, not the integrals.
        rr = {}
        for cfg in ('ref', 'prefer'):
            txt = case_text(c, cfg)
            txt = txt.replace('  maxiter 200\nend', '  maxiter 200\n  vectors input hcore\nend', 1)
            txt = txt.replace('  iterations 200\nend', '  iterations 200\n  vectors input hcore\nend', 1)
            rr[cfg] = run_one(nwchem, cpus, os.path.join(d, cfg + '_hcore'),
                              'fuzz', txt, np_, timeout)
        res['ref_hcore'], res['prefer_hcore'] = rr['ref'], rr['prefer']
        # A real integral bug moves EVERY prefer energy away from every ref
        # energy; if any (prefer*, ref*) pair agrees the Hamiltonians are the
        # same and only the SCF solution (state) differed.
        refs = [x['E'] for x in (r, rr['ref']) if x['rc'] == 0 and 'E' in x]
        prfs = [x['E'] for x in (p, rr['prefer']) if x['rc'] == 0 and 'E' in x]
        best = min([abs(a - b) for a in refs for b in prfs] or [1e9])
        if best <= tolE:
            verdict = 'ok'
            notes.append('SCF state dependence on the guess: some ref/prefer '
                         'pair agrees (dE=%.1e)' % best)
    json.dump({'case': {k: v for k, v in c.items() if k not in ('body', 'texts', 'dirname')}, 'res': res,
               'verdict': verdict, 'notes': notes},
              open(os.path.join(d, 'result.json'), 'w'), indent=1)
    if verdict == 'ok' and not os.environ.get('SIMINT_FUZZ_KEEP'):
        # keep only the inputs of good cases to save space
        for cfg in CONFIGS:
            for f in os.listdir(os.path.join(d, cfg)):
                if not f.endswith(('.nw', '.out')):
                    try:
                        os.remove(os.path.join(d, cfg, f))
                    except OSError:
                        pass
    return idx, c['desc'], verdict, notes, res


KINDS = ['lib', 'synth', 'roos', 'gfunc', 'mixed', 'cdfit', 'rimp2', 'bq', 'ghost',
         'relativ', 'ecp', 'gradmix', 'hess']


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--nwchem', required=True, help='nwchem executable to test')
    ap.add_argument('-n', type=int, default=50, help='number of cases (default 50)')
    ap.add_argument('--seed', type=int, default=1,
                    help='random seed; same seed + same options = same cases')
    ap.add_argument('--jobs', type=int, default=2,
                    help='cases run concurrently (default 2); each case runs its '
                         'three configurations one after another')
    ap.add_argument('--cpus', default=None,
                    help='taskset cpu list for all runs, e.g. 16-23 (Linux only)')
    ap.add_argument('--np', type=int, default=1, help='MPI ranks per run')
    ap.add_argument('--out', default='simint_fuzz_out',
                    help='output directory (default simint_fuzz_out)')
    ap.add_argument('--kinds', default=','.join(KINDS),
                    help='comma list of case kinds, cycled in order.  lib: library '
                         'basis, scf/dft/mp2; synth: random explicit s..f bases; '
                         'roos: general contractions (ANO); gfunc: g functions '
                         '(beyond Simint MAXAM, must fall back); mixed: Simint-capable '
                         'and SP-shell bases in one molecule; gradmix: gradients with '
                         'mixed shell types; hess: frequencies (second derivatives '
                         'stay with NWChem); cdfit: DFT with CD fitting basis; rimp2: '
                         'RI-MP2; bq: point charges; ghost: ghost centres; relativ: '
                         'Douglas-Kroll; ecp: ECP centres; cosmo (not in the default '
                         'list): COSMO solvation.  Default: all but cosmo')
    ap.add_argument('--tolE', type=float, default=5e-9,
                    help='energy tolerance in Eh; raised to 3e-10 * sum(Z) when larger')
    ap.add_argument('--tolG', type=float, default=3e-6, help='gradient tolerance, Eh/bohr')
    ap.add_argument('--timeout', type=int, default=600, help='seconds per NWChem run')
    ap.add_argument('--replay', metavar='CASEDIR',
                    help='rerun the saved inputs of one case directory (e.g. '
                         'fuzzdir/case0042) instead of generating cases; results '
                         'go to OUT/replay_<name>')
    a = ap.parse_args()
    kinds = a.kinds.split(',')
    bad = [k for k in kinds if k not in KINDS + ['cosmo']]
    if bad:
        sys.exit('simint_fuzz: unknown --kinds: ' + ','.join(bad))
    rng = random.Random(a.seed)
    a.out = os.path.abspath(a.out)
    a.nwchem = os.path.abspath(a.nwchem)
    check_args(a.nwchem, a.cpus, a.np)
    os.makedirs(a.out, exist_ok=True)
    cases = []
    if a.replay:
        src = os.path.abspath(a.replay)
        try:
            c = json.load(open(os.path.join(src, 'result.json')))['case']
            c['texts'] = {cfg: open(os.path.join(src, cfg, 'fuzz.nw')).read()
                          for cfg in CONFIGS}
        except OSError as e:
            sys.exit('simint_fuzz: cannot replay %s: %s' % (a.replay, e))
        c['dirname'] = 'replay_' + os.path.basename(src.rstrip('/'))
        cases.append(c)
    else:
        for i in range(a.n):
            kind = kinds[i % len(kinds)]
            crng = random.Random(rng.random())
            cases.append(gen_case(crng, kind))
    jobs = [(a.nwchem, a.cpus, a.out, i, c, a.np, a.tolE, a.tolG, a.timeout)
            for i, c in enumerate(cases)]
    summ = {'ok': 0, 'skip': 0, 'MISMATCH': 0, 'CRASH': 0}
    maxdE, rows = {}, []
    with cf.ThreadPoolExecutor(a.jobs) as ex:
        for idx, desc, verdict, notes, res in ex.map(one_case, jobs):
            summ[verdict] += 1
            print('%04d %-9s %-8s %s | %s' % (idx, cases[idx]['kind'], verdict,
                                              desc, ' '.join(notes)), flush=True)
            for n in notes:
                m = re.match(r'dE\((\w+)-(\w+)\)=(\S+)', n)
                if m:
                    k = (m.group(1), m.group(2))
                    maxdE[k] = max(maxdE.get(k, 0), float(m.group(3)))
    print('\nSUMMARY', summ)
    print('max |dE| per pair:', {'%s-%s' % k: '%.2e' % v for k, v in maxdE.items()})
    sys.exit(0 if not (summ['MISMATCH'] or summ['CRASH']) else
             (1 if summ['MISMATCH'] else 2))


if __name__ == '__main__':
    main()
