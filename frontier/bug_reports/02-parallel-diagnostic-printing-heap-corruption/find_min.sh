#!/bin/bash
# Find the smallest generator size that still crashes. Usage: ./find_min.sh [runs=8]
# For each "T N" pair, compile the generated file RUNS times and count FAILs (compiler exit != 0).
# Add extra compiler flags with FLAGS="...", e.g. FLAGS="-fopenmp" (host only, no offload).
cd "$(dirname "$(readlink -f "$0")")"; source ../../afar_env.sh
runs=${1:-8}; FLAGS=${FLAGS:--O2 -fopenmp --offload-arch=gfx90a}
d=$(mktemp -d)
for tn in "40 64" "20 32" "10 16" "4 16" "2 16" "2 8"; do
  set -- $tn; python3 -I gen_mre.py $1 $2 && mv mre_parallel_warning_print.f90 $d/m_$1_$2.f90
  nf=0
  for r in $(seq $runs); do amdflang -c $FLAGS $d/m_$1_$2.f90 -o /dev/null >/dev/null 2>&1 || nf=$((nf+1)); done
  echo "T=$1 N=$2 : FAIL $nf/$runs   (flags: $FLAGS)"
done
git checkout -- mre_parallel_warning_print.f90 2>/dev/null; rm -rf $d
