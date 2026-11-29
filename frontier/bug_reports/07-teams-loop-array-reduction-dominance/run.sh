#!/bin/bash
# FAIL = compile error (the bug). Compile-only: no GPU needed.
cd "$(dirname "$0")"; source ../../afar_env.sh
out=$(amdflang -c -fopenmp mre_teams_loop_array_reduction.f90 -o /dev/null 2>&1); rc=$?
[ $rc -eq 0 ] && echo "PASS (exit 0)" || { echo "FAIL (exit $rc)"; grep -m2 error <<<"$out" | sed 's/^/    /'; }
