# simint_fuzz: differential fuzzer for `int:prefer_simint`

Not part of the QA suite (no reference outputs, too slow for CI).  A developer
tool for checking that `set int:prefer_simint t` gives the same answers as the
default integral dispatch.  Design notes: `src/NWints/simint/simint.txt`.

## What it does

Generates random NWChem inputs (molecule, basis, method) and runs each in three
integral configurations:

| config   | meaning                                                  |
|----------|----------------------------------------------------------|
| `ref`    | default dispatch (no Simint 1e/2e)                        |
| `prefer` | `set int:prefer_simint t` (the code under test)           |
| `ci`     | `int:cando_txs f`, `int:cando_nw f` (Simint-only CI mode) |

Only `prefer` vs `ref` decides pass/fail (energy 5e-9 Eh or 3e-10 per unit of
nuclear charge, gradient 3e-6 Eh/bohr, frequencies 0.05 cm-1).  `ci` is
recorded for triage.  Details and the accuracy discussion are in the
docstring at the top of `simint_fuzz.py`.

## Requirements

* Python 3.9+ (standard library only)
* an NWChem binary built with Simint (`USE_SIMINT=1`)
* `mpirun` on `PATH`, Open MPI style (the script passes `--bind-to none --wdir`)
* `taskset` (Linux) only if you use `--cpus`
* `coverage.sh` additionally needs `gdb` and `taskset`, so it is Linux only

## Running

```
python3 simint_fuzz.py --nwchem $NWCHEM_TOP/bin/$NWCHEM_TARGET/nwchem \
    -n 200 --seed 1 --jobs 4 --out fuzzdir
```

Add `--cpus 16-23` to pin runs (Linux), `--np 2` for MPI ranks per run,
`--kinds lib,bq` to restrict the case types (`-h` explains each kind).
The same `--seed`, `-n` and `--kinds` regenerate the same cases.

One line is printed per case (`ok`, `skip`, `MISMATCH`, `CRASH`), then a
summary.  Exit status: 0 all agree, 1 a mismatch, 2 a crash where `ref` did not.
`skip` means all three configurations failed (unconvergeable random case);
it is not a failure.

## Looking at a failure

Each case is `fuzzdir/caseNNNN/`:

```
ref/ prefer/ ci/     fuzz.nw (input), fuzz.out, fuzz.err
result.json          verdict, notes (dE/dG/dF per pair), parsed results
```

Passing cases keep only `.nw` and `.out` (`SIMINT_FUZZ_KEEP=1` keeps all);
failing cases keep everything.  To rerun one case, e.g. after a fix:

```
python3 simint_fuzz.py --nwchem /path/to/nwchem --out fuzzdir --replay fuzzdir/case0042
```

This reruns the three saved inputs (not regenerated ones) and applies the same
verdict logic; results go to `fuzzdir/replay_case0042/`.  To debug by hand run
`mpirun -n 1 nwchem fuzzdir/case0042/prefer/fuzz.nw`.

## coverage.sh

```
coverage.sh /path/to/nwchem input.nw [cpulist] [callers]
```

Runs the input under gdb (input must contain `set int:prefer_simint t`) and
counts entries to each Simint and legacy integral kernel, to show that the
dispatch reaches Simint.  With `callers` it lists who called the legacy
kernels.  Expected remaining legacy users are listed in simint.txt.
