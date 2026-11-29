## Summary

`!$omp target teams loop reduction(+: array)` fails lowering to FIR with "operand #0 does not dominate this use". `target parallel loop` and `target teams distribute parallel do` with the same clause compile.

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

`mre_teams_loop_array_reduction.f90`:

```fortran
program p
  implicit none
  integer, parameter :: n = 1600
  integer(8) :: bs(4)
  integer :: i
  bs(:) = 0
  !$omp target teams loop reduction(+: bs) map(tofrom: bs)
  do i = 1, n
    bs(:) = bs(:) + i
  enddo
end program
```

## Command and output

```
$ amdflang -c -fopenmp mre_teams_loop_array_reduction.f90
error: loc("mre_teams_loop_array_reduction.f90":7:9): operand #0 does not dominate this use
error: verification of lowering to FIR failed
```

Host-only `-fopenmp` is enough: no offload flags, and any `-O` level fails.

## Expected

The file compiles, as it does with `target teams distribute parallel do reduction(+: bs)`.

Contact: jorge.galvezvallejo@anu.edu.au
