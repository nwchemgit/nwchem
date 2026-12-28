# Python 2: runs the OCE on every input in a directory, then the TCE on the
# combined result, and writes NAME.F (the generated Fortran).
# Usage: python2 ccsdt_qr_gen_run.py INDIR NAME EXCITATION_TYPES GENERAL_TYPES
import glob
import os
import sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import oce
import tce

indir, name, exc, gen = sys.argv[1:5]
combined = name + '.oce.out'
out = open(combined, 'w')
for inp in sorted(glob.glob(os.path.join(indir, '*.in'))):
    contracted = oce.readfromfile(inp)
    result = oce.ListOperatorSequences()
    result.join(contracted.performfullcontraction().deletedisconnected().simplify())
    result.writetofile(inp[:-3] + '.out')
    for line in open(inp[:-3] + '.out'):
        if line.strip():
            out.write(line)
out.close()
tree = tce.readfromfile(combined).breakdown().fullyfactorize()
code = tree.fortran77(name, exc.split(','), ['y'], ['i'], gen.split(','))
code.writetofile(name)
