#!/bin/bash
# Needs a GPU. From a login node: RUN="srun --jobid=<id> --overlap -n1 --gpus=1" ./run.sh
# Verdict: PASS only if the program prints PASS and exits 0; a GPU memory fault is FAIL.
cd "$(dirname "$0")"; source ../../afar_env.sh; RUN=${RUN:-}
for f in mre_array_reduce workaround_omp; do
  amdflang -O2 -fopenmp --offload-arch=gfx90a -fdo-concurrent=device $f.f90 -o $f.x || exit 1
  out=$($RUN ./$f.x 2>&1); rc=$?
  if [ $rc -eq 0 ] && grep -q '^ *PASS' <<<"$out"; then v=PASS; else v="FAIL (exit $rc)"; fi
  echo "$f: $v  (expect $([ $f = mre_array_reduce ] && echo FAIL || echo PASS))"
  grep -v 'Failed to load' <<<"$out" | head -3 | sed 's/^/     /'
done
rm -f *.x
