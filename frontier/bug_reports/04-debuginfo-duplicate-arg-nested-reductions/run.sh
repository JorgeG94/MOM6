#!/bin/bash
# FAIL = compiler error with -g (the bug); the no -g control is expected to PASS.
cd "$(dirname "$0")"; source ../../afar_env.sh
F="-c -O2 -fopenmp --offload-arch=gfx90a -fdo-concurrent=device"
for g in "-g" ""; do
  out=$(amdflang $g $F mre_nested_reduction_debuginfo.f90 -o /dev/null 2>&1); rc=$?
  [ $rc -eq 0 ] && v=PASS || v=FAIL
  echo "$v (exit $rc, expect $([ -n "$g" ] && echo FAIL || echo PASS))  \$ amdflang $g $F mre_nested_reduction_debuginfo.f90"
  [ $rc -ne 0 ] && grep -E -m6 'error|conflicting|!DI' <<<"$out" | sed 's/^/    /'
done
