#!/bin/bash
# Reproduce bug 01 with the AFAR 24.4.0 drop. Verdict from the compiler exit status.
#   FAIL = the compiler rejected or crashed on valid code (the bug); PASS = it compiled.
# Cases marked "expect FAIL" are the bug; "expect PASS" are controls/workarounds.
cd "$(dirname "$0")"; source ../../afar_env.sh
try() { # try <expect> <cmd...>
  local expect=$1; shift
  local out rc v; out=$("$@" -o /dev/null 2>&1); rc=$?
  [ $rc -eq 0 ] && v=PASS || v="FAIL"
  echo "$v (exit $rc, expect $expect)  \$ $*"
  [ $rc -ne 0 ] && grep -E -m3 'error|Segmentation|genPrivatizers' <<<"$out" | sed 's/^/    /'
}
try FAIL amdflang -c -fopenmp -fdo-concurrent=none mre_redefinition.f90
try FAIL amdflang -c -fopenmp -fdo-concurrent=host mre_redefinition.f90
try FAIL amdflang -c -fopenmp -fdo-concurrent=none mre_lookup_failure.f90
try FAIL amdflang -c -fopenmp mre_implicit_loop_index.f90
try FAIL amdflang -c -O2 -fopenmp --offload-arch=gfx90a -fdo-concurrent=device mre_offload.f90
# controls
try PASS amdflang -c mre_redefinition.f90
try PASS amdflang -c -O2 -fopenmp --offload-arch=gfx90a -fdo-concurrent=device -mmlir --enable-delayed-privatization=false mre_offload.f90
