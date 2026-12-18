#!/bin/bash
# Dispatch-coverage check for int:prefer_simint.
#
# Runs an NWChem input under gdb and counts how many times each integral
# kernel was entered.  With `set int:prefer_simint t` (put in the input
# file by the caller) the Simint kernels must be hit and the legacy
# kernels that Simint replaces must NOT be hit; otherwise the flag has
# silently stopped doing anything for that entry point.
#
# usage: coverage.sh /path/to/nwchem input.nw [cpulist] [callers]
# output: one "<symbol> <count>" line per kernel.  With a 4th argument
#         "callers": for the legacy kernels hf2_ hf2d_ hfderi_ int_hf1sp_
#         texas_hf2_m_ print how often each calling routine (frames 1-2 of
#         the backtrace) invoked them, to tell real dispatch leaks from the
#         expected users (see "Expected legacy users" in simint.txt).
# needs: gdb; a serial run (mpirun -n 1 is not used, gdb runs nwchem directly)
NW=$1; INP=$2; CPUS=${3:-0-3}; MODE=$4
if [ "$MODE" = callers ]; then
  G=$(mktemp)
  echo "set pagination off" > $G
  i=0
  for s in hf2_ hf2d_ hfderi_ int_hf1sp_ texas_hf2_m_; do i=$((i+1)); echo "break $s" >> $G; echo "commands $i" >> $G; echo "silent" >> $G; echo "bt 3" >> $G; echo "continue" >> $G; echo "end" >> $G; done
  echo "run $INP > /dev/null" >> $G
  taskset -c $CPUS gdb -batch -x $G $NW 2>&1 | grep -E "^#[12] " | sed -e "s/ (.*//" -e "s/0x[0-9a-f]* in //" | sort | uniq -c | sort -rn
  rm -f $G
  exit 0
fi
SYMS="nwcsim_hf2_ nwcsim_hf2_3c_ nwcsim_hf2_2c_ nwcsim_hf2d_ nwcsim_hf2d_3c_ nwcsim_hf2d_2c_ nwcsim_hf1_ hf2_ hf2d_ hfderi_ hf1_ int_hf1sp_ texas_hf2_m_ intd_1eh1_ intd_1epot_"
G=$(mktemp)
echo "set pagination off" > $G
echo "set breakpoint pending on" >> $G
i=0
for s in $SYMS; do i=$((i+1)); echo "break $s" >> $G; echo "ignore $i 1000000000" >> $G; done
echo "run $INP > /dev/null" >> $G
echo "python" >> $G
echo "import gdb" >> $G
echo "for b in gdb.breakpoints(): print('COUNT', b.location, b.hit_count)" >> $G
echo "end" >> $G
taskset -c $CPUS gdb -batch -x $G $NW 2>&1 | grep "^COUNT" | awk '{print $2, $3}'
rm -f $G
