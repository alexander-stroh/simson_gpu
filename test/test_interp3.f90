program t
  use mod_par, only: dp, pi
  use mod_solver, only: interp3
  implicit none
  integer, parameter :: n1=24, n2=12, n=65, nq=20000
  real(dp), allocatable :: f(:,:,:), yw(:), r(:), rh(:), q(:,:)
  real(dp) :: dx, dz, xl, zl, ex, emax, dmax
  integer :: i,k,j,m
  allocate(f(n1,n2,n), yw(n), r(nq), rh(nq), q(3,nq))
  xl = 2d0; zl = 1d0; dx = xl/n1; dz = zl/n2
  do j=1,n; yw(j) = 1d0+cos(pi*(j-1)/(n-1)); end do
  do j=1,n; do k=1,n2; do i=1,n1
    f(i,k,j) = sin(2*pi*(i-1)*dx/xl)*cos(2*pi*(k-1)*dz/zl)*(yw(j)**3 - yw(j))
  end do; end do; end do
  call random_number(q)
  q(1,:) = (3d0*q(1,:) - 1d0)*xl; q(2,:) = 2d0*q(2,:); q(3,:) = (3d0*q(3,:) - 1d0)*zl   ! also outside the period
  do m=1,nq; rh(m) = interp3(n1,n2,n,f,yw,q(1,m),q(2,m),q(3,m),dx,dz); end do
  !$acc data copyin(f,yw,q) copyout(r)
  !$acc parallel loop
  do m=1,nq
     r(m) = interp3(n1,n2,n,f,yw,q(1,m),q(2,m),q(3,m),dx,dz)
  end do
  !$acc end data
  emax = 0; dmax = 0
  do m=1,nq
     ex = sin(2*pi*q(1,m)/xl)*cos(2*pi*q(3,m)/zl)*(q(2,m)**3 - q(2,m))
     emax = max(emax, abs(rh(m)-ex)); dmax = max(dmax, abs(r(m)-rh(m)))
  end do
  print *, 'max |host - exact| =', emax, '   max |gpu - host| =', dmax
end program
