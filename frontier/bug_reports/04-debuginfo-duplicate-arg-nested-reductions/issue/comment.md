Cause, from the error message (not confirmed in the source): when the offloaded region is outlined, each of the two reductions of `t` gives a `DILocalVariable` for the same outlined argument (`arg: 6`), from lines 8 and 11 (plus one from the declaration on line 5). The IR verifier rejects two different variables for one argument. This looks like it is in the OpenMPIRBuilder outlining and not in the flang frontend, since the same source compiles without `-g`.

Workaround: compile that file without `-g`.
