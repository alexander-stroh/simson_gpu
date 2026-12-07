!***********************************************************************
! mod_cheb : Chebyshev-space column kernels (derivative, integration,
!            Chebyshev-tau Helmholtz solver).
!
! Direct transcriptions of blaq's dcheb.f, icheb.f, setmacrhs.f and the
! tau branch of trid.f, written for ONE column of n Chebyshev
! coefficients so that they can be called from inside OpenACC loops
! (one GPU thread per (kx,kz) wavenumber) and from host code.
!
! A column is passed with stride ld, i.e. as a(ld,n) with the data in
! a(1,:).  For arrays laid out as f(kx,kz,y) pass f(x,z,1) and
! ld = (number of kx)*(number of kz); for a plain vector pass ld = 1.
!***********************************************************************
module mod_cheb
  use mod_par, only: dp
  implicit none
contains

  !---------------------------------------------------------------------
  ! b = d(a)/dy in Chebyshev space (dcheb.f)
  !---------------------------------------------------------------------
  subroutine dcheb_c(n, ld, a, b)
    !$acc routine seq
    integer, value :: n, ld
    complex(dp), intent(in)  :: a(ld,n)
    complex(dp), intent(out) :: b(ld,n)
    integer :: i
    b(1,n-2) = 2d0*real(n-2,dp)*a(1,n-1)
    b(1,n-1) = 2d0*real(n-1,dp)*a(1,n)
    do i = n-3, 1, -1
       b(1,i) = b(1,i+2) + 2d0*real(i,dp)*a(1,i+1)
    end do
    b(1,n) = 0d0
    b(1,1) = 0.5d0*b(1,1)
  end subroutine dcheb_c

  !---------------------------------------------------------------------
  ! b = integral of a, zeroth coefficient = intcon (icheb.f)
  !---------------------------------------------------------------------
  subroutine icheb_c(n, ld, a, intcon, b)
    !$acc routine seq
    integer, value :: n, ld
    complex(dp), intent(in)  :: a(ld,n), intcon
    complex(dp), intent(out) :: b(ld,n)
    integer :: i
    do i = 3, n-1
       b(1,i) = (a(1,i-1)-a(1,i+1))*(0.5d0/real(i-1,dp))
    end do
    b(1,n) = a(1,n-1)*(0.5d0/real(n-1,dp))
    b(1,2) = a(1,1) - a(1,3)*0.5d0
    b(1,1) = intcon
  end subroutine icheb_c

  !---------------------------------------------------------------------
  ! Factorisation of the Chebyshev-tau matrix for (D^2 - hlam) u = f
  ! (matrix set-up of setmacrhs.f + eliminations of trid.f, tau branch)
  !   cm : modified sub-diagonal, di : inverse pivots,
  !   dr : weights of the full top (boundary) rows
  ! n must be odd.
  !---------------------------------------------------------------------
  subroutine tau_factor(n, ld, hlam, cm, di, dr)
    !$acc routine seq
    integer, value :: n, ld
    real(dp), value :: hlam
    real(dp), intent(out) :: cm(ld,n), di(ld,n), dr(ld,n)
    integer :: i
    real(dp) :: e
    ! matrix entries (setmacrhs.f)
    cm(1,1) = -0.25d0*hlam
    do i = 1, n-3
       cm(1,i+1) = -0.25d0/(real(i+1,dp)*real(i+2,dp))*hlam
       di(1,i)   = 1d0 + 0.5d0/(real(i,dp)*real(i+2,dp))*hlam
    end do
    di(1,n-2) = 1d0; di(1,n-1) = 1d0; di(1,n) = 1d0
    cm(1,n-1) = 0d0; cm(1,n) = 0d0
    ! eliminate upper off-diagonal (trid.f)
    di(1,n-5) = 1d0/di(1,n-5)
    cm(1,n-5) = cm(1,n-5)*di(1,n-5)
    di(1,n-4) = 1d0/di(1,n-4)
    cm(1,n-4) = cm(1,n-4)*di(1,n-4)
    do i = n-6, 1, -1
       e = -0.25d0/(real(i+1,dp)*real(i+2,dp))*hlam
       di(1,i) = 1d0/(di(1,i) - cm(1,i+2)*e)
       cm(1,i) = cm(1,i)*di(1,i)
    end do
    ! full top rows
    dr(1,n) = 1d0; dr(1,n-1) = 1d0
    dr(1,n-3) = 1d0 - cm(1,n-3)
    dr(1,n-2) = 1d0 - cm(1,n-2)
    do i = n-4, 3, -1
       dr(1,i) = 1d0 - cm(1,i)*dr(1,i+2)
    end do
    dr(1,1) = 1d0/(1d0 - cm(1,1)*dr(1,3))
    dr(1,2) = 1d0/(1d0 - cm(1,2)*dr(1,4))
  end subroutine tau_factor

  !---------------------------------------------------------------------
  ! Solve (D^2 - hlam) x = f with the factorisation from tau_factor.
  ! Boundary conditions: sum of even coefficients = bc1,
  !                      sum of odd  coefficients = bc2
  ! (i.e. x(+1) = bc1+bc2, x(-1) = bc1-bc2).
  ! homog = 1 : f is taken as zero (f is not referenced).
  ! x and f must be different arrays.
  !---------------------------------------------------------------------
  subroutine tau_solve(n, ld, hlam, cm, di, dr, bc1, bc2, homog, f, x)
    !$acc routine seq
    integer, value :: n, ld
    real(dp), value :: hlam, bc1, bc2
    integer, value :: homog
    real(dp), intent(in) :: cm(ld,n), di(ld,n), dr(ld,n)
    complex(dp), intent(in) :: f(ld,n)
    complex(dp), intent(out) :: x(ld,n)
    integer :: i
    real(dp) :: rk1, rk2, rk3, rk4, rk5, d, e
    if (homog /= 0) then
       do i = 1, n
          x(1,i) = 0d0
       end do
    else
       ! right-hand side (setmacrhs.f)
       d = 2d0
       rk3 = 1d0/24d0
       do i = 2, n-6
          rk1 = rk3
          rk2 = -0.5d0/(d*(d+2d0))
          rk3 = 0.25d0/((d+1d0)*(d+2d0))
          d = d + 1d0
          x(1,i+2) = rk1*f(1,i) + rk2*f(1,i+2) + rk3*f(1,i+4)
       end do
       rk1 = 0.25d0/((d+1d0)*(d+2d0))
       rk2 = -0.5d0/(d*(d+2d0))
       rk4 = -0.5d0/((d+1d0)*(d+3d0))
       rk5 = 0.25d0/((d+2d0)*(d+3d0))
       d   = 0.25d0/((d+3d0)*(d+4d0))
       x(1,3)   = 0.25d0*f(1,1) + f(1,5)/24d0 - f(1,3)/6d0
       x(1,n-3) = rk3*f(1,n-5) + rk2*f(1,n-3)
       x(1,n-2) = rk1*f(1,n-4) + rk4*f(1,n-2)
       x(1,n-1) = rk5*f(1,n-3)
       x(1,n)   = d*f(1,n-2)
       ! eliminate upper off-diagonal
       x(1,n-3) = x(1,n-3)*di(1,n-5)
       x(1,n-2) = x(1,n-2)*di(1,n-4)
       do i = n-4, 3, -1
          e = -0.25d0/(real(i-1,dp)*real(i,dp))*hlam
          x(1,i) = (x(1,i) - x(1,i+2)*e)*di(1,i-2)
       end do
    end if
    ! full top rows
    x(1,1) = bc1 - x(1,n)
    x(1,2) = bc2 - x(1,n-1)
    do i = 5, n-2, 2
       x(1,1) = x(1,1) - x(1,i)*dr(1,i)
       x(1,2) = x(1,2) - x(1,i-1)*dr(1,i-1)
    end do
    x(1,1) = (x(1,1) - x(1,3)*dr(1,3))*dr(1,1)
    x(1,2) = x(1,2)*dr(1,2)
    ! eliminate lower off-diagonal
    do i = 3, n
       x(1,i) = x(1,i) - cm(1,i-2)*x(1,i-2)
    end do
  end subroutine tau_solve

  !---------------------------------------------------------------------
  ! Row coefficients of the Chebyshev-tau matrix and right-hand side for
  ! tau_up (divisions are expensive on GPUs with slow double precision):
  !   tt(1,i) = 1/(4 i (i+1)), tt(2,i) = 1/(4 (i+1)(i+2)), tt(3,i) = 1/(2 i (i+2))
  !---------------------------------------------------------------------
  subroutine tau_table(n, tt)
    integer, intent(in) :: n
    real(dp), intent(out) :: tt(3,n)
    integer :: i
    do i = 1, n
       tt(1,i) = 0.25d0/(real(i,dp)*real(i+1,dp))
       tt(2,i) = 0.25d0/(real(i+1,dp)*real(i+2,dp))
       tt(3,i) = 0.5d0/(real(i,dp)*real(i+2,dp))
    end do
  end subroutine tau_table

  !---------------------------------------------------------------------
  ! (D^2 - hlam) x = f with x(+-1) = 0 for nr = 1 or 2 right-hand sides at
  ! once, first of two sweeps: matrix set-up, right-hand side, elimination
  ! of the upper off-diagonal and the full top rows (tau_factor and the
  ! first part of tau_solve in ONE backward loop; the same arithmetic, the
  ! sums of the top rows are taken from the highest coefficient down).
  ! In place: xa, xb hold f on entry.  On exit x(1:2) are final and x(3:n)
  ! wait for the forward sweep  x(i) = x(i) - cm(i-2)*x(i-2), i = 3..n.
  ! d1, d2: first two coefficients of the homogeneous solution with the
  ! boundary sums (1,1), which continues with the same forward sweep
  ! (its odd-index part alone is the solution for (1,0), the even-index
  ! part that for (0,1)).  n must be odd.  With nr = 1 xb is not used.
  ! tt: the coefficients that depend on the row only, from tau_table.
  !---------------------------------------------------------------------
  subroutine tau_up(n, ld, hlam, nr, xa, xb, cm, d1, d2, tt)
    !$acc routine seq
    integer, value :: n, ld, nr
    real(dp), value :: hlam
    complex(dp), intent(inout) :: xa(ld,n), xb(ld,n)
    real(dp), intent(out) :: cm(ld,n), d1, d2
    real(dp), intent(in) :: tt(3,n)
    integer :: i, m
    real(dp) :: c0, e, d0, dii, cmi, cm1, cm2, drm, dr1, dr2, ra, rb, rc
    complex(dp) :: fa0, fa1, fa2, fa3, fa4, xam, xa1, xa2, sao, sae
    complex(dp) :: fb0, fb1, fb2, fb3, fb4, xbm, xb1, xb2, sbo, sbe
    fa1 = 0d0; fa2 = 0d0; fa3 = 0d0; fa4 = 0d0; xa1 = 0d0; xa2 = 0d0; sao = 0d0; sae = 0d0
    fb1 = 0d0; fb2 = 0d0; fb3 = 0d0; fb4 = 0d0; xb1 = 0d0; xb2 = 0d0; sbo = 0d0; sbe = 0d0
    fb0 = 0d0; xbm = 0d0
    cm1 = 0d0; cm2 = 0d0; dr1 = 1d0; dr2 = 1d0; dii = 1d0
    cm(1,n-1) = 0d0; cm(1,n) = 0d0
    do i = n-2, 1, -1
       m = i + 2                                  ! row that is completed in this pass
       ! matrix entries and elimination at index i (setmacrhs.f, trid.f)
       ra = tt(1,i); rc = tt(2,i); rb = -tt(3,i)
       if (i >= 2) then
          c0 = -ra*hlam
       else
          c0 = -0.25d0*hlam
       end if
       e = -rc*hlam
       if (i >= n-3) then
          cmi = c0
       else
          d0 = 1d0 - rb*hlam
          if (i >= n-5) then
             dii = 1d0/d0
          else
             dii = 1d0/(d0 - cm2*e)
          end if
          cmi = c0*dii
       end if
       cm(1,i) = cmi
       ! weight of row m in the full top rows
       if (m >= n-1) then
          drm = 1d0
       else
          drm = 1d0 - cm2*dr2
       end if
       ! right-hand side of row m, elimination of the upper off-diagonal
       fa0 = xa(1,i)
       if (m == 3) then
          xam = 0.25d0*fa0 + fa4/24d0 - fa2/6d0
       else if (m >= n-1) then
          xam = ra*fa0
       else if (m >= n-3) then
          xam = ra*fa0 + rb*fa2
       else
          xam = ra*fa0 + rb*fa2 + rc*fa4
       end if
       if (m <= n-4) then
          xam = (xam - xa2*e)*dii
       else if (m <= n-2) then
          xam = xam*dii
       end if
       xa(1,m) = xam
       if (nr == 2) then
          fb0 = xb(1,i)
          if (m == 3) then
             xbm = 0.25d0*fb0 + fb4/24d0 - fb2/6d0
          else if (m >= n-1) then
             xbm = ra*fb0
          else if (m >= n-3) then
             xbm = ra*fb0 + rb*fb2
          else
             xbm = ra*fb0 + rb*fb2 + rc*fb4
          end if
          if (m <= n-4) then
             xbm = (xbm - xb2*e)*dii
          else if (m <= n-2) then
             xbm = xbm*dii
          end if
          xb(1,m) = xbm
       end if
       ! full top rows (sum of the odd / even coefficients = 0)
       if (m >= n-1) then
          if (m == n) then
             sao = -xam; sbo = -xbm
          else
             sae = -xam; sbe = -xbm
          end if
       else if (mod(m,2) == 1) then
          sao = sao - xam*drm; sbo = sbo - xbm*drm
       else
          sae = sae - xam*drm; sbe = sbe - xbm*drm
       end if
       fa4 = fa3; fa3 = fa2; fa2 = fa1; fa1 = fa0; xa2 = xa1; xa1 = xam
       fb4 = fb3; fb3 = fb2; fb2 = fb1; fb1 = fb0; xb2 = xb1; xb1 = xbm
       cm2 = cm1; cm1 = cmi; dr2 = dr1; dr1 = drm
    end do
    ! now cm1 = cm(1), cm2 = cm(2), dr1 = dr(3), dr2 = dr(4)
    d1 = 1d0/(1d0 - cm1*dr1)
    d2 = 1d0/(1d0 - cm2*dr2)
    xa(1,1) = sao*d1; xa(1,2) = sae*d2
    if (nr == 2) then
       xb(1,1) = sbo*d1; xb(1,2) = sbe*d2
    end if
  end subroutine tau_up

  !---------------------------------------------------------------------
  ! value at y=+1 (sum of coefficients) and at y=-1 (alternating sum)
  !---------------------------------------------------------------------
  subroutine cheb_at_p1(n, ld, a, s)
    !$acc routine seq
    integer, value :: n, ld
    complex(dp), intent(in) :: a(ld,n)
    complex(dp), intent(out) :: s
    integer :: i
    s = 0d0
    do i = 1, n
       s = s + a(1,i)
    end do
  end subroutine cheb_at_p1

  subroutine cheb_at_m1(n, ld, a, s)
    !$acc routine seq
    integer, value :: n, ld
    complex(dp), intent(in) :: a(ld,n)
    complex(dp), intent(out) :: s
    integer :: i
    s = 0d0
    do i = 1, n, 2
       s = s + a(1,i)
    end do
    do i = 2, n, 2
       s = s - a(1,i)
    end do
  end subroutine cheb_at_m1

  !---------------------------------------------------------------------
  ! derivative at y=+1 (sum of n^2 a_n) and at y=-1 (sum of (-1)^(n+1) n^2 a_n)
  !---------------------------------------------------------------------
  subroutine cheb_d_at_pm1(n, ld, a, sp, sm)
    !$acc routine seq
    integer, value :: n, ld
    complex(dp), intent(in) :: a(ld,n)
    complex(dp), intent(out) :: sp, sm
    integer :: i
    real(dp) :: q
    sp = 0d0; sm = 0d0
    do i = 2, n
       q = real(i-1,dp)**2
       sp = sp + q*a(1,i)
       if (mod(i,2) == 0) then
          sm = sm + q*a(1,i)
       else
          sm = sm - q*a(1,i)
       end if
    end do
  end subroutine cheb_d_at_pm1

  !---------------------------------------------------------------------
  ! Zero-flux walls for a solution x of (D^2 - hlam) x = f obtained with
  ! Dirichlet conditions: weights c1, c2 of the homogeneous solutions with
  ! (bc1,bc2) = (1,0) (even, x = 1 at both walls) and (0,1) (odd, x = +-1),
  ! whose wall derivatives are +-g1 and g2.  dp1, dm1: derivative of x at
  ! y = +1, -1.  ibc = 1: zero flux at y = -1, 2: at y = +1, 3: at both.
  !---------------------------------------------------------------------
  subroutine neumann_weights(ibc, dp1, dm1, g1, g2, c1, c2)
    !$acc routine seq
    integer, value :: ibc
    complex(dp), intent(in) :: dp1, dm1
    real(dp), value :: g1, g2
    complex(dp), intent(out) :: c1, c2
    if (ibc == 1) then
       c1 = dm1/(g1 + g2); c2 = -c1
    else if (ibc == 2) then
       c1 = -dp1/(g1 + g2); c2 = c1
    else
       c1 = -(dp1 - dm1)/(2d0*g1); c2 = -(dp1 + dm1)/(2d0*g2)
    end if
  end subroutine neumann_weights

  !---------------------------------------------------------------------
  ! Walls that are followed by a conducting slab (tbc = 4): the solution
  ! satisfies  dx/dy = c x - r  at y = -1  and  dx/dy = -c x + r  at y = +1
  ! (c > 0: conductance of the slab for this wavenumber, r: its outer
  ! temperature and heat source, mean mode only).  x was obtained with the
  ! wall values xp (y = +1) and xm (y = -1); weights c1, c2 of the
  ! homogeneous solutions as in neumann_weights (values 1, 1 and +1, -1 at
  ! y = +1, -1; wall derivatives +-g1 and g2).
  !---------------------------------------------------------------------
  subroutine robin_weights(c, r, xp, xm, dp1, dm1, g1, g2, c1, c2)
    !$acc routine seq
    real(dp), value :: c, r, xp, xm, g1, g2
    complex(dp), intent(in) :: dp1, dm1
    complex(dp), intent(out) :: c1, c2
    c1 = (2d0*r - (dp1 - dm1) - c*(xp + xm))/(2d0*(g1 + c))
    c2 = (-(dp1 + dm1) - c*(xp - xm))/(2d0*(g2 + c))
  end subroutine robin_weights

end module mod_cheb
