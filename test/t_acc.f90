program t
  use cufft
  use openacc
  implicit none
  integer, parameter :: n=64, m=8
  complex(8), allocatable :: a(:,:), b(:,:)
  integer :: plan, ierr, i, j
  allocate(a(n,m), b(n,m))
  do j=1,m; do i=1,n
     a(i,j) = cmplx(cos(2*3.141592653589793d0*(i-1)*j/n), 0d0, 8)
  end do; end do
  b = a
  ierr = cufftPlanMany(plan, 1, [n], [n], 1, n, [n], 1, n, CUFFT_Z2Z, m)
  !$acc data copy(a)
  !$acc host_data use_device(a)
  ierr = ierr + cufftExecZ2Z(plan, a, a, CUFFT_FORWARD)
  ierr = ierr + cufftExecZ2Z(plan, a, a, CUFFT_INVERSE)
  !$acc end host_data
  !$acc parallel loop collapse(2)
  do j=1,m; do i=1,n
     a(i,j) = a(i,j)/n
  end do; end do
  !$acc end data
  print *, 'ierr', ierr, ' maxerr', maxval(abs(a-b)), ' ngpu', acc_get_num_devices(acc_device_nvidia)
end program
