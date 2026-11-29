## Summary

`!$omp declare target enter(x)` and `to(x)` on a named constant (`PARAMETER`) is an error, but `!$omp declare target(x)` for the same entity only gives a warning. The two forms should agree.

## Compiler

AMD flang 24.0.0git, AFAR drop `therock-afar-24.4.0-multiarch-10.3.0-a71da8f` (ROCm/llvm-project `af5d6a9790939cc301486abeec5a51ee48f59c18`).
Download: https://repo.radeon.com/rocm/misc/flang/therock-afar-24.4.0-multiarch-10.3.0-a71da8f.tar.bz2

```
$ amdflang --version
<PASTE FULL OUTPUT>
```

## Reproducer

`mre_dt_param.f90`:

```fortran
module m
  implicit none
  real, parameter :: tab(0:3) = [1.0, 2.0, 3.0, 4.0]
  !$omp declare target enter(tab)
end module
```

## Command and output

```
$ amdflang -c -fopenmp mre_dt_param.f90
error: 'tab' must be an extended list item
warning: The entity with PARAMETER attribute is used in a DECLARE TARGET directive
```

| directive | result |
|-----------|--------|
| `declare target enter(tab)` | the error above, plus the PARAMETER warning |
| `declare target to(tab)` | same error (plus the `to` deprecation warnings) |
| `declare target(tab)` | only `warning: The entity with PARAMETER attribute is used in a DECLARE TARGET directive` |

## Expected

The clause forms and the argument form behave the same: either all warn about the `PARAMETER`, or all are an error.

Contact: jorge.galvezvallejo@anu.edu.au
