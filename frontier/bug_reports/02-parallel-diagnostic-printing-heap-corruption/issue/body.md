## Summary

flang crashes at random on valid code: `double free or corruption`, `corrupted size vs. prev_size` or a segfault, from inside `fir::RecordType::print`. The same command fails or succeeds from run to run. The trigger is an ordinary warning (the `loop` -> `simd` rewrite warning) emitted for many functions in one file, with derived types that form a pointer cycle.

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

`gen_mre.py` writes `mre_parallel_warning_print.f90` (64 subroutines, 40 derived types `t0 -> t1 -> ... -> t0` with pointer components; about 1060 lines):

```python
import sys
T = int(sys.argv[1]) if len(sys.argv) > 1 else 40
N = int(sys.argv[2]) if len(sys.argv) > 2 else 64
o = ["module m", "  implicit none"]
for t in range(T):
    o += [f"  type :: t{t}", f"    type(t{(t+1)%T}), pointer :: p => null()",
          "    real, allocatable :: v(:,:)", "  end type"]
o.append("contains")
for n in range(N):
    o += [f"  subroutine s{n}(x, a, ni, nj, nk)",
          "    type(t0), intent(in) :: x", "    integer, intent(in) :: ni, nj, nk",
          "    real, intent(inout) :: a(ni,nj,nk)", "    integer :: i, j, k",
          "    !$omp target map(tofrom: a)", "    do k = 1, nk",
          "      !$omp loop collapse(2)", "      do j = 1, nj ; do i = 1, ni",
          "        a(i,j,k) = a(i,j,k) + x%p%v(i,j)", "      enddo ; enddo",
          "    enddo", "    !$omp end target", f"  end subroutine s{n}"]
o.append("end module m")
open("mre_parallel_warning_print.f90", "w").write("\n".join(o) + "\n")
```

Run as `python3 gen_mre.py 40 64`. Each generated subroutine looks like this (the type chain is a cycle):

```fortran
  subroutine s0(x, a, ni, nj, nk)
    type(t0), intent(in) :: x
    integer, intent(in) :: ni, nj, nk
    real, intent(inout) :: a(ni,nj,nk)
    integer :: i, j, k
    !$omp target map(tofrom: a)
    do k = 1, nk
      !$omp loop collapse(2)
      do j = 1, nj ; do i = 1, ni
        a(i,j,k) = a(i,j,k) + x%p%v(i,j)
      enddo ; enddo
    enddo
    !$omp end target
  end subroutine s0
```

## Commands

```
python3 gen_mre.py 40 64
for t in 1 2 3 4 5 6 7 8; do
  amdflang -c -O2 -fopenmp --offload-arch=gfx90a mre_parallel_warning_print.f90 -o /dev/null
done
```

## Output

Crashes in some runs and not in others: between 1 and 6 of the 8 in our runs. One set of runs:

```
run 1: double free or corruption
run 2: double free or corruption
run 3: no crash
...
run 7: double free or corruption
run 8: no crash
```

The warning that each function emits (always printed):

```
warning: Detected standalone OpenMP `loop` directive with thread binding, the associated loop will be rewritten to `simd`.
```

Stack from a real source file (MOM6 `MOM_continuity_PPM.F90`):

```
corrupted size vs. prev_size while consolidating
 #9 _int_free
#10 cfree
#11 llvm::SmallPtrSetImplBase::Grow(unsigned int)
 ... fir::RecordType::print / fir::PointerType::print / fir::BoxType::print, repeated ...
#66 mlir::Diagnostic::operator<<(mlir::Operation&)
#67 mlir::OpState::emitWarning(llvm::Twine const&)
#68 GenericLoopConversionPattern::rewriteToSimdLoop(mlir::omp::LoopOp, ...)
#69 GenericLoopConversionPattern::matchAndRewrite(mlir::omp::LoopOp, ...)
 ...
#77 GenericLoopConversionPass::runOnOperation()
```

The warning text in the build logs of that project comes out interleaved character by character.

## Expected

No crash. The compile succeeds every time, with the warnings.

## Also observed

- `-mmlir --mlir-disable-threading` gives no crash in four out of four runs.
- The same crash also comes from `verifyPrivateVarList<mlir::omp::LoopOp>` -> `OpState::emitError`, when the errors of a different bug are reported.

Contact: jorge.galvezvallejo@anu.edu.au
