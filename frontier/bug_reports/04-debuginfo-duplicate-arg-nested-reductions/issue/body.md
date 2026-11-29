## Summary

With `-g`, two nested `do concurrent` loops that reduce into the same variable, inside an offloaded `do concurrent`, fail with "conflicting debug info for argument" and "failed to create the LLVM module". Without `-g` the file compiles.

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

`mre_nested_reduction_debuginfo.f90`:

```fortran
subroutine s(n, mu, mv, dk)
  integer, intent(in) :: n
  logical, intent(in) :: mu(n,n), mv(n,n)
  integer, intent(out) :: dk(n)
  integer :: j, k, t
  do concurrent (k=1:n)
    t = 0
    do concurrent (j=1:n, mu(j,k)) reduce(max:t)
      t = 1
    end do
    do concurrent (j=1:n, mv(j,k)) reduce(max:t)
      t = 1
    end do
    dk(k) = t
  end do
end subroutine
```

## Commands and output

```
$ amdflang -g -c -O2 -fopenmp --offload-arch=gfx90a -fdo-concurrent=device mre_nested_reduction_debuginfo.f90
conflicting debug info for argument
#dbg_declare(ptr %5, !122, !DIExpression(), !110)
#dbg_declare(ptr %5, !123, !DIExpression(), !113)
!117 = !DILocalVariable(name: "t", arg: 6, scope: !71, file: !2, line: 5, type: !3)
!122 = !DILocalVariable(name: "t", arg: 6, scope: !71, file: !2, line: 11, type: !3)
!123 = !DILocalVariable(name: "t", arg: 6, scope: !71, file: !2, line: 8, type: !3)
...
error: failed to create the LLVM module

$ amdflang -c -O2 -fopenmp --offload-arch=gfx90a -fdo-concurrent=device mre_nested_reduction_debuginfo.f90
(compiles)
```

## Expected

The file compiles with `-g`.

Contact: jorge.galvezvallejo@anu.edu.au
