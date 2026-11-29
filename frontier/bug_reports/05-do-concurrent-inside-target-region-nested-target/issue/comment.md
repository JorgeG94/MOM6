Cause, from the IR dump above (the rest not confirmed in the source): `DoConcurrentConversionPass` (`omp-do-concurrent-conversion{map-to=device}`) converts every `do concurrent` into `omp.target { teams { parallel { distribute { wsloop }}}}`, including one already inside an `omp.target`. The result is an `omp.target` nested in an `omp.target`.

Expected behavior: a `do concurrent` inside a target region is left as a loop, or mapped to `parallel do`/`simd` inside the existing kernel. At least a diagnostic.

Workaround: replace the inner `do concurrent` with a plain `do`. The enclosing construct still parallelizes the outer loop. In the application where this was found (MOM6, 50 loops in 4 files) the inner loops were skipped silently, with no error.
