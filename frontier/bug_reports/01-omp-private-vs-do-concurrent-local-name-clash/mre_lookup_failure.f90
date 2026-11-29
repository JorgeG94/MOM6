! Mirror of mre_redefinition.f90 with the OpenMP loop first.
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
