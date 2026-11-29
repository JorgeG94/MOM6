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
