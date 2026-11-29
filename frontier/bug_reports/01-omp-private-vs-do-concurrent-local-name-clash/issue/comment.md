Cause, as read from the flang source (not confirmed by a debugger or a fix upstream):

`privatizeSymbol<OpType>` (`flang/lib/Lower/Support/Utils.cpp`) builds the privatizer name from the variable and its type only, and looks it up with `moduleOp.lookupSymbol<OpType>(name)`. The lookup is typed, so a symbol of the other kind (`fir.local` vs `omp.private`) with the same name is not found, and a second op with the same name is created. Both live in the same module symbol table. The do-concurrent-to-OpenMP conversion also derives `<name>.omp` from the `fir.local`, which is where `genPrivatizers` crashes.

A local change on an earlier amd-staging snapshot that avoided the failure: when the name is taken by an op of the other kind, append a suffix (`_omp` / `_local`).

Workarounds:
- `-mmlir --enable-delayed-privatization=false` on the affected file. Limitation: on that path `!$omp target teams loop ... private(...)` fails with `not yet implemented: Unhandled clause FIRSTPRIVATE in TARGET construct`.
- Rename the variable in one of the two constructs.
