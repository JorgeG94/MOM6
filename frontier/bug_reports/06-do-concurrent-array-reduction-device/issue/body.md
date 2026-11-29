## Summary

A `reduce(+: array)` locality spec on a `do concurrent` offloaded with `-fdo-concurrent=device` gives `HSA_STATUS_ERROR_MEMORY_FAULT` or garbage. The equivalent `!$omp target teams distribute parallel do reduction(+: array)` gives the correct result.

## Compiler

AMD flang 24.0.0git, AFAR drop `therock-afar-24.4.0-multiarch-10.3.0-a71da8f` (ROCm/llvm-project `af5d6a9790939cc301486abeec5a51ee48f59c18`).
Download: https://repo.radeon.com/rocm/misc/flang/therock-afar-24.4.0-multiarch-10.3.0-a71da8f.tar.bz2

```
$ amdflang --version
AMD flang version 24.0.0git (https://github.com/ROCm/llvm-project.git af5d6a9790939cc301486abeec5a51ee48f59c18)
Target: x86_64-unknown-linux-gnu
Thread model: posix
InstalledDir: <AFAR>/lib/llvm/bin
Configuration file: <AFAR>/lib/llvm/bin/flang.cfg
Distribution: AMD AFAR drop #24.4.0 11/11/26
```

Target: AMD Instinct MI250X (`gfx90a`), Frontier.

## Reproducer

`mre_array_reduce.f90`:

```fortran
program p
  implicit none
  integer, parameter :: n = 1600
  integer(8) :: bs(4)
  integer :: i
  bs(:) = 0
  do concurrent (i=1:n) reduce(+: bs)
    bs(:) = bs(:) + i
  enddo
  print '(a,4i21)', 'do concurrent reduce(+: array) ', bs
  if (all(bs == int(n,8)*(n+1)/2)) then
    print '(a)', 'PASS'
  else
    print '(a,i0)', 'FAIL expected ', int(n,8)*(n+1)/2
    error stop 1
  end if
end program
```

For comparison, `workaround_omp.f90` (same program, explicit OpenMP):

```fortran
program p
  implicit none
  integer, parameter :: n = 1600
  integer(8) :: bs(4)
  integer :: i
  bs(:) = 0
  !$omp target teams distribute parallel do reduction(+: bs) map(tofrom: bs)
  do i = 1, n
    bs(:) = bs(:) + i
  enddo
  print '(a,4i21)', 'omp distribute parallel do reduction(+: array) ', bs
  if (all(bs == int(n,8)*(n+1)/2)) then
    print '(a)', 'PASS'
  else
    print '(a,i0)', 'FAIL expected ', int(n,8)*(n+1)/2
    error stop 1
  end if
end program
```

## Commands

```
amdflang -O2 -fopenmp --offload-arch=gfx90a -fdo-concurrent=device mre_array_reduce.f90 -o mre_array_reduce.x && ./mre_array_reduce.x
amdflang -O2 -fopenmp --offload-arch=gfx90a -fdo-concurrent=device workaround_omp.f90 -o workaround_omp.x && ./workaround_omp.x
```

## Output

```
mre_array_reduce:  Warning: Queue error - HSA_STATUS_ERROR_MEMORY_FAULT
workaround_omp:    omp distribute parallel do reduction(+: array)  1280800 1280800 1280800 1280800  expected 1280800
```

The same fault with `integer(4)`, `integer(8)` and `real(8)` arrays.

## Expected

`1280800 1280800 1280800 1280800`, as the OpenMP version prints.

## Also observed

- Scalar `do concurrent` reductions on the device (`+`, `max`, `min`, `.or.`) are correct.
- The array reduction with `-fdo-concurrent=host` is correct.
- In a larger case (array `reduce(+:)` together with `local(e, k)` and a `max` reduction, array not mapped by the user) there was no fault, but the result was garbage: `-7115687411245383680` instead of `3312800`.

Contact: jorge.galvezvallejo@anu.edu.au
