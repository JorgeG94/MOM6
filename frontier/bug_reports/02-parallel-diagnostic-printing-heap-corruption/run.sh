#!/bin/bash
# Bug 02: compile the same valid file several times; flang crashes in some runs, at random.
# Verdict per run from the compiler exit status: FAIL = crash (the bug), PASS = compiled.
cd "$(dirname "$(readlink -f "$0")")"; source ../../afar_env.sh
[[ -f mre_parallel_warning_print.f90 ]] || python3 -I gen_mre.py 40 64
F="-c -O2 -fopenmp --offload-arch=gfx90a"
compile() { # compile <extra flags...>; prints PASS or FAIL plus the first crash line
  local out rc; out=$(amdflang $F "$@" mre_parallel_warning_print.f90 -o /dev/null 2>&1); rc=$?
  if [ $rc -eq 0 ]; then echo "PASS"; else
    echo "FAIL (exit $rc) $(grep -m1 -oE 'double free.*|corrupted.*|Segmentation fault|malloc\(\).*|free\(\).*' <<<"$out")"
  fi
}
nf=0
for t in 1 2 3 4 5 6 7 8; do v=$(compile); echo "run $t: $v"; [[ $v == FAIL* ]] && nf=$((nf+1)); done
echo "default threading: FAIL $nf/8 (expect some FAIL; random)"
nf=0
for t in 1 2 3 4; do v=$(compile -mmlir --mlir-disable-threading); [[ $v == FAIL* ]] && nf=$((nf+1)); done
echo "with -mmlir --mlir-disable-threading: FAIL $nf/4 (expect 0)"
