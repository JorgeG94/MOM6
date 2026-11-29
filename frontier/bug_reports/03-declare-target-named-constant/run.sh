#!/bin/bash
# FAIL if the clause form and the argument form of declare target disagree on a named constant.
cd "$(dirname "$0")"; source ../../afar_env.sh
amdflang -c -fopenmp mre_dt_param.f90 -o /dev/null >/tmp/dt_clause.$$ 2>&1; rc1=$?
amdflang -c -fopenmp mre_dt_param_argform.f90 -o /dev/null >/tmp/dt_arg.$$ 2>&1; rc2=$?
echo "declare target enter(tab): exit $rc1"; grep -E 'error|warning' /tmp/dt_clause.$$ | sed 's/^/    /'
echo "declare target(tab):       exit $rc2"; grep -E 'error|warning' /tmp/dt_arg.$$ | sed 's/^/    /'
rm -f /tmp/dt_clause.$$ /tmp/dt_arg.$$
if [ $rc1 -eq $rc2 ]; then echo PASS; else echo "FAIL (clause form exit $rc1, argument form exit $rc2)"; exit 1; fi
