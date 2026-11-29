## Summary

If one procedure uses a variable in an OpenMP `private` clause (explicit, or the implicit private index of a `parallel do`) and in a `do concurrent ... local(...)` specifier, flang fails: a redefinition error, a failed privatizer lookup, or a segfault in `DoConcurrentConversion::genPrivatizers`. Which one depends on the order of the two constructs and on `-fdo-concurrent`. Without `-fopenmp` the same source compiles.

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

## Reproducer

`mre_redefinition.f90`:

```fortran
subroutine s(a, n)
  integer :: n
  real :: a(n)
  integer :: i, ii
  do concurrent (ii=1:n) local(i)
    i = ii
    a(i) = 0.
  enddo
  !$omp parallel do private(i)
  do ii = 1, n
    i = ii
    a(i) = 1.
  enddo
end subroutine
```

`mre_lookup_failure.f90` (OpenMP loop first):

```fortran
subroutine s(a, n)
  integer :: n
  real :: a(n)
  integer :: i, ii
  !$omp parallel do private(i)
  do ii = 1, n
    i = ii
    a(i) = 1.
  enddo
  do concurrent (ii=1:n) local(i)
    i = ii
    a(i) = 0.
  enddo
end subroutine
```

`mre_implicit_loop_index.f90` (no `private` clause):

```fortran
subroutine s(a, n)
  integer :: n
  real :: a(n)
  integer :: j, jj
  !$omp parallel do
  do j = 1, n
    a(j) = 1.
  enddo
  do concurrent (jj=1:n) local(j)
    j = jj
    a(j) = 0.
  enddo
end subroutine
```

`mre_offload.f90`:

```fortran
subroutine s(a, n)
  integer :: n
  real :: a(n)
  integer :: i, ii
  do concurrent (ii=1:n) local(i)
    i = ii
    a(i) = 0.
  enddo
  !$omp target
  !$omp loop private(i)
  do ii = 1, n
    i = ii
    a(i) = 1.
  enddo
  !$omp end target
end subroutine
```

## Commands and output

```
$ amdflang -c -fopenmp -fdo-concurrent=none mre_redefinition.f90
error: loc("mre_redefinition.f90":4:14): redefinition of symbol named '_QFsEi_private_i32'
error: verification of lowering to FIR failed

$ amdflang -c -fopenmp -fdo-concurrent=host mre_redefinition.f90
 #3 (anonymous namespace)::DoConcurrentConversion::genPrivatizers(...)
 #4 (anonymous namespace)::DoConcurrentConversion::genParallelOp(...)
 #5 (anonymous namespace)::DoConcurrentConversion::matchAndRewrite(fir::DoConcurrentOp, ...)
flang-24: error: unable to execute command: Segmentation fault (core dumped)

$ amdflang -c -fopenmp -fdo-concurrent=none mre_lookup_failure.f90
error: loc("mre_lookup_failure.f90":6:9): failed to lookup privatizer op with symbol: '@_QFsEi_private_i32'
error: verification of lowering to FIR failed

$ amdflang -c -fopenmp mre_implicit_loop_index.f90
error: failed to lookup privatizer op with symbol: '@_QFsEj_private_i32'

$ amdflang -c -O2 -fopenmp --offload-arch=gfx90a -fdo-concurrent=device mre_offload.f90
Segmentation fault in DoConcurrentConversion::genPrivatizers

$ amdflang -c mre_redefinition.f90
(compiles)
```

## Expected

All of these compile.

Contact: jorge.galvezvallejo@anu.edu.au
