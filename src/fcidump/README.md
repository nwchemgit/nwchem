# FCIDUMP output

`task scf fcidump` and `task dft fcidump` write an FCIDUMP file
(Knowles & Handy, Comput. Phys. Commun. 54, 75 (1989)) named
`<permanent_dir>/<start name>.fcidump`.

## Symmetry labels (`ISYM`, `ORBSYM`)

If the calculation is run in an **abelian** point group, the header carries
the irrep of every orbital in `ORBSYM` and the irrep of the wavefunction in
`ISYM`, using the **Molpro irrep numbering**.  This is not NWChem's own
irrep numbering, so the labels are translated.

| Group | Molpro numbering (1, 2, 3, ...) |
|-------|---------------------------------|
| D2h   | Ag, B3u, B2u, B1g, B1u, B2g, B3g, Au |
| C2v   | A1, B1, B2, A2 |
| C2h   | Ag, Au, Bu, Bg |
| D2    | A, B3, B2, B1 |
| Cs    | A', A'' |
| C2    | A, B |
| Ci    | Ag, Au |
| C1    | A (all orbitals 1) |

Source: Molpro manual, "Symmetry" section (Tables 2-4), cross-checked
against PySCF `pyscf.tools.fcidump.ORBSYM_MAP`.  The symmetry is that of the
`symmetry` directive of the geometry (e.g. `symmetry d2h`), so a lower
subgroup can be requested for a higher-symmetry molecule.

`ISYM` is 1 for closed-shell wavefunctions.  For restricted open-shell
cases it is the direct product of the irreps of the singly occupied
orbitals (Molpro irreps are bit-encoded, so this is an XOR).  For UHF
`ISYM` is written as 1.

Symmetry-forbidden integrals are not written.  A forbidden integral larger
than 1e-10 is treated as an error; smaller values are numerical noise and
are set to zero.

## Limitations

* **Non-abelian point groups are not supported** (e.g. D4h, C4v, Td, Oh,
  C3v).  Every orbital is then labelled 1 and `ISYM=1`, and a message is
  printed.  The FCIDUMP convention needs an abelian group, and NWChem does
  not reduce a non-abelian group to an abelian subgroup for this file.
  Request an abelian subgroup explicitly, e.g. `symmetry d2h` for a
  linear molecule or a D4h molecule, `symmetry c2v` for C4v.
* Only the `scf` and `dft` theories are supported.
* **UHF / ODFT references are not supported** and stop with an error
  before any file is written (the MO integral transformation only uses
  the alpha orbitals, so the file would not describe the UHF
  determinant).  Use RHF or ROHF.

## Using the SCF module (no DFT needed)

A Hartree-Fock FCIDUMP can be produced directly with the SCF module:

    scf
      rhf            # or: rohf / triplet, etc.
      singlet
    end
    fcidump
      orbitals molecular
      freeze 1       # optional frozen core
    end
    task scf fcidump

The orbitals are read from the SCF vectors file (`scf:output vectors`,
so a user-specified `vectors output` name is honored).  `NELEC`, `MS2`
and frozen-core handling are the same as for DFT; for ROHF `MS2` is the
number of open shells.  The energy of the lowest determinant recomputed
from the file equals the SCF energy (see
`QA/tests/fcidump_scf_rhf/check_energy_pyscf.py`).

## Tests

`QA/tests/fcidump_scf_{rhf,rohf}` run the SCF module (RHF with a frozen
core, high-spin ROHF).
`QA/tests/fcidump_symm_<group>` for c1, cs, ci, c2, c2v, c2h, d2 and d2h run
N2 in each group.  `QA/tests/fcidump_symm_d2h/compare_orbsym_pyscf.py`
compares the resulting `ORBSYM` with PySCF.
