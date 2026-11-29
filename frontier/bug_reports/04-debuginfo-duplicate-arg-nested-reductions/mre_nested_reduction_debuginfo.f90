subroutine s(n, mu, mv, dk)
  integer, intent(in) :: n
  logical, intent(in) :: mu(n,n), mv(n,n)
  integer, intent(out) :: dk(n)
  integer :: j, k, t
  do concurrent (k=1:n) local(t)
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
