From reading the source (not confirmed): `OmpStructureChecker::CheckObjectList` in `flang/lib/Semantics/check-omp-structure.cpp` rejects the named constant for the `to`/`enter` clauses before the `PARAMETER` warning is reached.

Strictly, OpenMP asks for variables or procedures in these clauses, so an error can be argued. But the argument form and the clause forms should agree, and the existing `PARAMETER` warning suggests the intent is to accept named constants with a warning. The workaround is to use the argument form `declare target(tab)`.
