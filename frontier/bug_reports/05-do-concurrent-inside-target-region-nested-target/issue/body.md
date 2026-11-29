## Summary

With `-fdo-concurrent=device`, a `do concurrent` loop inside an `!$omp target` region is converted to a second, nested `omp.target`. Nothing diagnoses this. At `-O2` the inner loop is silently skipped on the GPU and the program prints wrong results.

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

`mre_target_region.f90`:

```fortran
program v
  implicit none
  integer, parameter :: ni = 40, nj = 40
  real :: a(ni,nj)
  integer :: i, j
  a = 1.0
  !$omp target map(tofrom: a)
  do j = 1, nj
    do concurrent (i=1:ni)
      a(i,j) = a(i,j) + real(i+j)
    enddo
  enddo
  !$omp end target
  print *, 'mre_target_region sum =', sum(a), '  expected 67200.'
  if (abs(sum(a)-67200.) < 1.) then
    print '(a)', 'PASS'
  else
    print '(a)', 'FAIL'
    error stop 1
  end if
end program
```

`mre_teams_loop.f90` (same, with a combined construct):

```fortran
program v
  implicit none
  integer, parameter :: ni = 40, nj = 40
  real :: a(ni,nj)
  integer :: i, j
  a = 1.0
  !$omp target teams loop map(tofrom: a)
  do j = 1, nj
    do concurrent (i=1:ni)
      a(i,j) = a(i,j) + real(i+j)
    enddo
  enddo
  print *, 'teams_loop sum =', sum(a), '  expected 67200.'
  if (abs(sum(a)-67200.) < 1.) then
    print '(a)', 'PASS'
  else
    print '(a)', 'FAIL'
    error stop 1
  end if
end program
```

## Commands

```
amdflang -O2 -fopenmp --offload-arch=gfx90a -fdo-concurrent=device mre_target_region.f90 -o mre_target_region && ./mre_target_region
amdflang -O0 -fopenmp --offload-arch=gfx90a -fdo-concurrent=device mre_target_region.f90 -o mre_target_region && ./mre_target_region
amdflang -O2 -fopenmp --offload-arch=gfx90a -fdo-concurrent=device mre_teams_loop.f90 -o mre_teams_loop && ./mre_teams_loop
amdflang -O0 -fopenmp --offload-arch=gfx90a -fdo-concurrent=device mre_teams_loop.f90 -o mre_teams_loop && ./mre_teams_loop
amdflang -O2 -fopenmp --offload-arch=gfx90a -fdo-concurrent=device mre_teams_loop.f90 -o mre_teams_loop_fb && OMP_TARGET_OFFLOAD=DISABLED ./mre_teams_loop_fb

# IR after the conversion pass:
amdflang -fc1 -fopenmp -fdo-concurrent=device -emit-hlfir \
  -mmlir --mlir-print-ir-after=omp-do-concurrent-conversion mre_target_region.f90 -o /dev/null 2>&1 \
  | grep -E "^ *omp\.target" | cut -c1-60
```

## Output

```
mre_target_region -O2:  mre_target_region 1600. WRONG
mre_target_region -O0:  mre_target_region 1600. WRONG
mre_teams_loop    -O2:  teams_loop 1600. WRONG
mre_teams_loop    -O0:  Warning: Queue error - HSA_STATUS_ERROR_MEMORY_FAULT
mre_teams_loop    -O2, OMP_TARGET_OFFLOAD=DISABLED:  OMP: Error #13: Assertion failure at kmp_csupport.cpp(652).
```

IR after `omp-do-concurrent-conversion`:

```
omp.target kernel_type(generic) map_entries(%16 -> %arg0
    omp.target kernel_type(spmd) host_eval(%53 -> %arg3,
```

Stack of the host-fallback assertion: `__kmpc_fork_teams` -> `__kmp_join_call` -> `__kmpc_end_serialized_parallel` -> assert.

## Expected

The sum is `67200`. A `do concurrent` inside a target region should not be wrapped in another `omp.target`. If it is not supported, there should be a diagnostic.

## Also observed

- The same wrong result for these enclosing constructs: `target`, `target teams`, `target teams loop`, `target teams distribute`, `target teams distribute parallel do`, `target parallel loop`.
- A `do concurrent` nested in a top-level `do concurrent` is fine.
- `-fdo-concurrent=host` and `-fdo-concurrent=none` give the correct result.

Contact: jorge.galvezvallejo@anu.edu.au
