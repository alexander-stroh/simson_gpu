!***********************************************************************
! mod_solver : fields and the three building blocks of a blaq time step
!
!   prhs_init    (prhs.f)      partial right-hand sides for the first step
!   nonlin       (nonlinbl.f)  nonlinear term u x omega in physical space
!   linear_step  (linearbl.f)  implicit (Crank-Nicolson) step, Chebyshev tau
!
! Formulation (as blaq): velocity-vorticity; unknowns are the wall-normal
! velocity v (through phi = laplace v) and the wall-normal vorticity omy
! for every (kx,kz) /= (0,0), plus the mean profiles u0(y), w0(y).
! Main storage (all (kx,kz,y), Fourier in x,z):
!   u(:,:,:,1:3)  velocities on the y collocation points; between nonlin
!                 and linear_step it holds the nonlinear term H*(nxp*nzp)
!   omx, omz      streamwise / spanwise vorticity (y collocation points)
!   pv, pomy      partial right-hand sides (Chebyshev coefficients)
!   th, dth, pth  scalar, d(scalar)/dy, partial rhs (th holds H_theta
!                 between nonlin and linear_step)
!***********************************************************************
module mod_solver
  use mod_par
  use mod_cheb
  use mod_fft
  use openacc
  implicit none

  complex(dp), allocatable :: u(:,:,:,:), omx(:,:,:), omz(:,:,:)
  complex(dp), allocatable :: umean(:,:,:,:)   ! mean3d: sum of the Chebyshev coefficients of u, v, w over the samples (4: work)
  real(dp) :: mean_n = 0d0
  logical :: mean_slab = .false.              ! mean3d with z-slabs: add the field of this linear step to the sum
  complex(dp), allocatable :: pv(:,:,:), pomy(:,:,:)
  complex(dp), allocatable :: th(:,:,:,:), dth(:,:,:,:), pth(:,:,:,:)
  ! conjugate heat transfer: Laplacian of the temperature-side field of each pair (scalar lsrc), and
  ! the factor tfx on the wall gradient of the fluid field that the solid field takes at a channel wall
  complex(dp), allocatable :: lth(:,:,:,:)
  integer  :: lsrc(mxcht) = 1
  real(dp) :: tfx(mxsc) = 0d0
  real(dp), allocatable :: puw(:,:)            ! (ny,2+nsc) mean-mode partial rhs (host)

  ! nonlinear work arrays
  complex(rp), allocatable :: cb(:,:,:)        ! (nxh,nzp,nyb)
  real(rp), allocatable :: ru(:,:,:,:), rom(:,:,:,:), rth(:,:,:,:)
  real(rp), allocatable :: rcht(:,:,:,:)     ! physical T_f, T_s for the conjugate heat transfer (nxp,nzp,ny,2)

  ! linear work arrays (nkx,nz,nyb)
  complex(dp), allocatable, dimension(:,:,:) :: h1, h2, h3, hv, homy, w1, w2, ph, phh, &
       omy, domy, domyh, v, vh, vh2, dv, ox, oz
  complex(dp), allocatable, dimension(:,:,:,:) :: hth, thc, dthc, lthc
  real(dp), allocatable, dimension(:,:,:) :: cm, di, dr
  real(dp), allocatable :: ttau(:,:)          ! (3,ny) row coefficients of the tau solver
  ! immersed boundary (rough_mode 2): thickness of the forcing layer of the velocities (rgh_delta) and of
  ! the temperature coupling (cht_delta) at every point, table for the interpolation weights in y
  real(dp), allocatable :: dlr(:,:,:), dlc(:,:,:), ydi(:,:)
  ! rgh_smooth 4 with two probes (the default): the points of the forcing layer as a list with their
  ! interpolation stencils and the coefficients of the target, which is linear in the probe values.
  ! All of this is geometry and is computed once (ibm_list); the kernel in nonlin then only evaluates
  ! the probes and a few products per point.
  logical :: lfast = .false.
  integer :: nact = 0
  integer, allocatable :: lpt(:,:)             ! (3,nact) x, z, y index of the point
  integer, allocatable :: lsi(:,:)             ! (18,nact) nodes ia(4), ka(4), j0 of the stencils of the two probes
  real(rp), allocatable :: lsw(:,:)            ! (24,nact) their weights wx(4), wy(4), wz(4)
  real(rp), allocatable :: lco(:,:)            ! (20,nact) coefficients of the target, cutoff, normal
  complex(dp), allocatable :: hm(:,:), um(:,:) ! mean-mode exchange (ny,*)

  ! time integral of u,v,w,theta inside the roughness (nxp,nzp,nrint,3+nsc)
  real(dp), allocatable :: rint(:,:,:,:)
  integer :: nrint = 0

  ! statistics
  integer :: nstat = 14                        ! 9 + 5*max(nsc,1)
  real(dp), allocatable :: stat(:,:)           ! (ny,nstat) accumulated sums
  real(dp) :: stat_n = 0d0, stat_t0 = 0d0, stat_t1 = 0d0
  character(len=6), allocatable :: stat_name(:)

  ! mean-flow diagnostics (updated in every linear step)
  real(dp) :: dudy_upp = 0d0, dudy_low = 0d0, ubulk = 0d0, ucl = 0d0
  logical :: lin_done = .false.               ! a linear step has been taken (exact_fields)

contains

  subroutine solver_alloc()
    integer :: ns, m, k, jlo, jup
    character(len=2) :: tag
    ns = max(nsc,1)
    ! statistics: 9 velocity moments, then T, TT, uT, vT, wT of every scalar
    nstat = 9 + 5*ns
    allocate(stat_name(nstat))
    stat_name(1:9) = [character(len=6) :: 'U','V','W','uu','vv','ww','uv','uw','vw']
    do m = 1, ns
       k = 9 + 5*(m-1)
       tag = ''
       if (m > 1) write(tag,'(i0)') m
       stat_name(k+1) = 'T'//trim(tag);  stat_name(k+2) = 'TT'//trim(tag); stat_name(k+3) = 'uT'//trim(tag)
       stat_name(k+4) = 'vT'//trim(tag); stat_name(k+5) = 'wT'//trim(tag)
    end do
    allocate(u(nkx,nz,ny,3), omx(nkx,nz,ny), omz(nkx,nz,ny), pv(nkx,nz,ny), pomy(nkx,nz,ny))
    if (nsc > 0) then
       allocate(th(nkx,nz,ny,ns), dth(nkx,nz,ny,ns), pth(nkx,nz,ny,ns))
    else
       allocate(th(1,1,1,1), dth(1,1,1,1), pth(1,1,1,1))        ! no scalars: placeholders only
    end if
    allocate(puw(ny,2+ns))
    allocate(cb(nxh,nzp,nyb), ru(nxp,nzp,nyb,3), rom(nxp,nzp,nyb,3))
    if (nsc > 0) then
       allocate(rth(nxp,nzp,nyb,5))
    else
       allocate(rth(1,1,1,5))
    end if
    ! work arrays of the linear part: slabs of nzb spanwise wavenumbers, all y
    allocate(h1(nkx,nzb,ny), h2(nkx,nzb,ny), h3(nkx,nzb,ny), hv(nkx,nzb,ny), homy(nkx,nzb,ny))
    allocate(w1(nkx,nzb,ny), w2(nkx,nzb,ny), ph(nkx,nzb,ny), phh(nkx,nzb,ny), omy(nkx,nzb,ny))
    allocate(domy(nkx,nzb,ny), domyh(nkx,nzb,ny), v(nkx,nzb,ny), vh(nkx,nzb,ny), vh2(nkx,nzb,ny))
    allocate(dv(nkx,nzb,ny), ox(nkx,nzb,ny), oz(nkx,nzb,ny))
    if (nsc > 0) then
       allocate(hth(nkx,nzb,ny,ns), thc(nkx,nzb,ny,ns), dthc(nkx,nzb,ny,ns))
    else
       allocate(hth(1,1,1,1), thc(1,1,1,1), dthc(1,1,1,1))
    end if
    if (ncht > 0) then
       allocate(lth(nkx,nz,ny,ncht), lthc(nkx,nzb,ny,ncht))
    else
       allocate(lth(1,1,1,1), lthc(1,1,1,1))
    end if
    lth = 0
    allocate(cm(nkx,nzb,ny), di(nkx,nzb,ny), dr(nkx,nzb,ny), ttau(3,ny))
    call tau_table(ny, ttau)
    allocate(hm(ny,2+ns), um(ny,4+2*ns), stat(ny,nstat))
    u = 0; omx = 0; omz = 0; pv = 0; pomy = 0; th = 0; dth = 0; pth = 0; puw = 0; stat = 0
    hm = 0; um = 0
    nrint = 1
    if (rough) nrint = 2*rgh_maxyn + 2
    ! blaq mask without integral term and without scalars: the integral is not stored
    if (rough .and. rough_mode == 0 .and. rgh_ampl2 == 0d0 .and. nsc == 0) nrint = 1
    if (rough .and. rough_mode == 2) nrint = ny
    allocate(rint(nxp,nzp,nrint,3+ns))
    rint = 0d0
    do m = 1, ncht                         ! alpha_s/alpha_f = (k_s/k_f)/(c_s/c_f)
       pr(2*m) = pr(2*m-1)*cht_c(m)/cht_k(m)
    end do
    ! Walls of the scalars (tbc < 0: automatic).  A temperature field of a conjugate pair has no meaning
    ! at a wall that lies in the other material: it gets zero flux there, so that its continuation is not
    ! tied to the wall value of the other material (which bends it sharply behind the coupling layer).
    do m = 1, ns
       if (tbc(m) < 0) then
          tbc(m) = 0
          if (m <= 2*ncht .and. rough .and. rough_mode == 2) then
             jlo = minloc(ywall, 1); jup = maxloc(ywall, 1)
             if (mod(m,2) == 1) then           ! fluid field: walls inside the solid
                if (all(sdf(:,:,jlo) <= 0d0)) tbc(m) = tbc(m) + 1
                if (all(sdf(:,:,jup) <= 0d0)) tbc(m) = tbc(m) + 2
             else                              ! solid field: walls inside the fluid
                if (all(sdf(:,:,jlo) > 0d0)) tbc(m) = tbc(m) + 1
                if (all(sdf(:,:,jup) > 0d0)) tbc(m) = tbc(m) + 2
                ! where the solid field takes the heat flux, its continuation T_w + (k_f/k_s)(T_f - T_w)
                ! carries the heat flux of the fluid field, also through the channel wall
                if (tbc(m) /= 0 .and. cht_neu == 1 .and. cht_k(m/2) >= 1d0) tfx(m) = 1d0/cht_k(m/2)
             end if
          end if
       end if
    end do
    if (any(tbc(1:ns) /= 0)) write(*,'(a,16i2)') ' Scalar walls (0 values, 1 zero flux lower, 2 upper, 3 both, 4 slab):', tbc(1:ns)
    do m = 1, ns
       if (tbc(m) == 4) write(*,'(a,i2,a,f9.5,a,f10.4)') ' Scalar ', m, ': conducting slab of thickness ', slab_l(m), &
            ' behind both walls of the box, outer temperature ', slab_t(m)
    end do
    if (any(tfx(1:ns) > 0d0)) write(*,'(a,16f7.4)') ' Wall gradient of the solid fields / wall gradient of their fluid fields:', tfx(1:ns)
    do m = 1, ncht
       lsrc(m) = 2*m - 1
       if (cht_k(m) < 1d0) lsrc(m) = 2*m
    end do
    !$acc enter data copyin(alfa, beta, dyi, pr, tbc, tfx, slab_l, lsrc, lth, source_u, eta, rgh_h, rint, ywall, sdf, snx, sny, snz)
    !$acc enter data copyin(u, omx, omz, pv, pomy, th, dth, pth, stat, hm, um, ttau)
    !$acc enter data create(cb, ru, rom, rth)
    if (cht) then
       if (.not. (rough .and. rough_mode == 2)) stop 'cht needs rough = .true. and rough_mode = 2'
       if (cht_delta == 0d0) cht_delta = rgh_delta
       if (cht_delta == 0d0) stop 'cht needs a layer thickness (cht_delta or rgh_delta)'
       allocate(rcht(nxp,nzp,ny,2))
       do m = 1, ncht
          write(*,'(a,i2,a,i2,a,i2,a,f9.4,a,f9.4,a,f9.4,a,f10.5)') ' Conjugate heat transfer, pair', m, ': scalars', &
               2*m-1, ',', 2*m, '  Pr =', pr(2*m-1), '  k_s/k_f =', cht_k(m), '  (rho c)_s/(rho c)_f =', cht_c(m), &
               '  Pr of the solid field =', pr(2*m)
       end do
    else
       allocate(rcht(1,1,1,2))
    end if
    rcht = 0d0
    !$acc enter data copyin(rcht)
    allocate(ydi(4,ny))
    call stencil_table(ny, ywall, ydi)
    if (rough .and. rough_mode == 2) then
       allocate(dlr(nxp,nzp,ny), dlc(nxp,nzp,ny))
       do k = 1, ny
          do m = 1, nzp
             do jlo = 1, nxp
                dlr(jlo,m,k) = layer_thick(rgh_delta, snx(jlo,m,k), sny(jlo,m,k), snz(jlo,m,k), ywall(k) - sdf(jlo,m,k)*sny(jlo,m,k), &
                                           xl/real(nx,dp), zl/real(nz,dp), pi/real(ny-1,dp), rgh_lnorm)
                dlc(jlo,m,k) = layer_thick(cht_delta, snx(jlo,m,k), sny(jlo,m,k), snz(jlo,m,k), ywall(k) - sdf(jlo,m,k)*sny(jlo,m,k), &
                                           xl/real(nx,dp), zl/real(nz,dp), pi/real(ny-1,dp), rgh_lnorm)
             end do
          end do
       end do
    else
       allocate(dlr(1,1,1), dlc(1,1,1))
       dlr = 0d0; dlc = 0d0
    end if
    !$acc enter data copyin(ydi, dlr, dlc)
    !$acc enter data copyin(pfa_a, pfa_b, pfa_y0, pfa_w)
    call ibm_list()
    !$acc enter data copyin(lpt, lsi, lsw, lco)
    !$acc enter data create(h1, h2, h3, hv, homy, w1, w2, ph, phh, omy, domy, domyh)
    !$acc enter data create(v, vh, vh2, dv, ox, oz, hth, thc, dthc, lthc, cm, di, dr)
    if (mean3d) then
       allocate(umean(nkx,nz,ny,4)); umean = 0
       !$acc enter data copyin(umean)
    end if
  end subroutine solver_alloc

  !---------------------------------------------------------------------
  ! mean3d: add the present velocity field to the running sum
  !---------------------------------------------------------------------
  subroutine mean_accum()
    ! Chebyshev coefficients of u, v, w of the last linear step (double precision in every build)
    integer :: j, z, x
    ! with z-slabs (nzb < nz) the sum is taken inside linear_step instead (mean_slab)
    if (.not. lin_done .or. nzb /= nz) return
    !$acc parallel loop collapse(3) present(h1, v, h3, umean)
    do j = 1, ny
       do z = 1, nz
          do x = 1, nkx
             umean(x,z,j,1) = umean(x,z,j,1) + h1(x,z,j)
             umean(x,z,j,2) = umean(x,z,j,2) + v(x,z,j)
             umean(x,z,j,3) = umean(x,z,j,3) + h3(x,z,j)
          end do
       end do
    end do
    mean_n = mean_n + 1d0
  end subroutine mean_accum

  ! component i of the mean on the collocation points -> umean(:,:,:,4) on the host
  subroutine mean_phys(i)
    integer, intent(in) :: i
    integer :: z0, nzl, x, z, j
    do z0 = 0, nz-1, nzb
       nzl = min(nzb, nz-z0)
       !$acc parallel loop collapse(3) present(w1, umean)
       do j = 1, ny
          do z = 1, nzl
             do x = 1, nkx
                w1(x,z,j) = umean(x,z0+z,j,i)
             end do
          end do
       end do
       call dct_bwd(nzl, z0, w1, umean(1,1,1,4), .false.)
    end do
    !$acc update host(umean(:,:,:,4))
  end subroutine mean_phys

  !=====================================================================
  ! Fill the padded spectral buffer cb with a batch of xz planes of f.
  !   mode 0: f     mode 1: i*alfa*f     mode 2: i*beta*f
  ! Padding/oddball handling as in getpxz_z.f (ipad=1).
  !=====================================================================
  subroutine fill_cb(f, y0, nyl, mode)
    complex(dp), intent(in) :: f(nkx,nz,ny)
    integer, intent(in) :: y0, nyl, mode
    integer :: x, zp, j, z
    complex(dp) :: val
    !$acc parallel loop collapse(3) present(f, cb, alfa, beta) private(z, val)
    do j = 1, nyb
       do zp = 1, nzp
          do x = 1, nxh
             z = 0
             if (zp <= nz/2) then
                z = zp
             else if (zp >= nzp-nz/2+2) then
                z = zp - (nzp-nz)
             end if
             if (z == 0 .or. x > nkx .or. j > nyl) then
                cb(x,zp,j) = 0d0
             else
                val = f(x,z,y0+j)
                if (mode == 1) val = iu*alfa(x)*val
                if (mode == 2) val = iu*beta(z)*val
                cb(x,zp,j) = val
             end if
          end do
       end do
    end do
    call ptoc(1)
  end subroutine fill_cb

  !=====================================================================
  ! Truncate the spectral buffer cb to the coarse grid and store it in f
  ! (putpxz_z.f); the oddball mode is set to zero.
  !=====================================================================
  subroutine store_cb(f, y0, nyl)
    complex(dp), intent(inout) :: f(nkx,nz,ny)
    integer, intent(in) :: y0, nyl
    integer :: x, z, j, zp
    !$acc parallel loop collapse(3) present(f, cb) private(zp)
    do j = 1, nyl
       do z = 1, nz
          do x = 1, nkx
             if (z == nz/2+1) then
                f(x,z,y0+j) = 0d0
             else
                zp = z
                if (z > nz/2) zp = z + nzp - nz
                f(x,z,y0+j) = cb(x,zp,j)
             end if
          end do
       end do
    end do
    call ptoc(1)
  end subroutine store_cb


  !=====================================================================
  ! Target value for the mirror forcing (rough_mode = 1) at a point lying
  ! a depth d = (surface height) - (wall distance) > 0 inside the body.
  !   f(1:ny) with stride ld : the field along y at this (x,z)
  !   ys      : wall distance of the mirror point, measured from the same
  !             wall as yw
  !   yw(ny)  : wall distance of the collocation points (decreasing for the
  !             lower wall, increasing in index for the upper wall: isgn)
  ! 4-point Lagrange interpolation in y, then  target = -S(eta)*f(mirror)
  !=====================================================================
  function mirror_target(ld, n, f, yw, ys, sfac, upper) result(tg)
    !$acc routine seq
    integer, value :: ld, n
    real(rp), intent(in) :: f(ld,n)
    real(dp), intent(in) :: yw(n)
    real(dp), value :: ys, sfac
    integer, value :: upper
    real(dp) :: tg, yy(4), w, val, yq
    integer :: j, j0, k, m
    ! work with the distance from the lower wall: yw(j) = 1+eta(j),
    ! decreasing in j.  For the upper wall the mirror point is at 2 - ys.
    yq = ys
    if (upper /= 0) yq = 2d0 - ys
    ! find j with yw(j) >= yq > yw(j+1)
    j = 1
    do k = 1, n-1
       if (yw(k) >= yq) j = k
    end do
    j0 = min(max(j-1, 1), n-3)
    do k = 1, 4
       yy(k) = yw(j0+k-1)
    end do
    val = 0d0
    do k = 1, 4
       w = 1d0
       do m = 1, 4
          if (m /= k) w = w*(yq - yy(m))/(yy(k) - yy(m))
       end do
       val = val + w*f(1,j0+k-1)
    end do
    tg = -sfac*val
  end function mirror_target

  !=====================================================================
  ! Smoothing function of the internal layer, eta = depth/rgh_delta
  !=====================================================================
  function smooth_s(e, ityp) result(sv)
    !$acc routine seq
    real(dp), value :: e
    integer, value :: ityp
    real(dp) :: sv
    if (e >= 1d0) then
       sv = 0d0
    else if (ityp == 1) then
       sv = 1d0 - e
    else if (ityp == 3) then
       ! zero first moment: no net tangential flux in the solid layer for a
       ! linear near-wall profile
       sv = (1d0 - e)**2*(1d0 - 2.5d0*e)
    else
       sv = 0.5d0*(1d0 + cos(pi*e))
    end if
  end function smooth_s

  !=====================================================================
  ! Weight of the wall-normal velocity component of the mirror target,
  ! target_n = smooth_n * u_n(mirror point).
  !   ityp 1, 2 : -S(eta)      (flow reversal of all components)
  !   ityp 3    : +(1-eta)^3   (even reflection; with smooth_s(.,3) for the
  !               tangential part the target is solenoidal to leading order)
  !=====================================================================
  function smooth_n(e, ityp) result(sv)
    !$acc routine seq
    real(dp), value :: e
    integer, value :: ityp
    real(dp) :: sv
    if (e >= 1d0) then
       sv = 0d0
    else if (ityp == 3) then
       sv = (1d0 - e)**3
    else
       sv = -smooth_s(e, ityp)
    end if
  end function smooth_n


  !=====================================================================
  ! Interpolation of a physical-space field f(nxp,nzp,ny) at the point
  ! (xq, yq, zq): 4-point Lagrange in each direction (periodic, uniform in
  ! x and z; the non-uniform collocation points in y, yw = wall distance).
  !=====================================================================
  !=====================================================================
  ! Thickness of the forcing layer below the surface (rough_mode 2).
  !   rd > 0 : rd
  !   rd < 0 : -rd grid cells along the surface normal (an1,an2,an3),
  !            = -rd*(|n_x| dx + |n_y| dy(y) + |n_z| dz) with the collocation
  !            spacings dx = xl/nx, dz = zl/nz and the local Chebyshev spacing
  !            dy = pi/(ny-1)*sqrt(y(2-y)) at the foot point y = yf.
  ! The value is the same for all points on one normal.
  !=====================================================================
  function layer_thick(rd, an1, an2, an3, yf, dxc, dzc, dth, lnorm) result(dl)
    !$acc routine seq
    real(dp), value :: rd, an1, an2, an3, yf, dxc, dzc, dth
    integer, value :: lnorm
    real(dp) :: dl, yc
    if (rd > 0d0) then
       dl = rd
    else
       yc = min(max(yf, 0d0), 2d0)
       if (lnorm == 2) then
          ! smooth along a curved surface (no kinks where a normal component changes sign)
          dl = -rd*sqrt((an1*dxc)**2 + (an2*max(dth*sqrt(yc*(2d0 - yc)), 0.5d0*dth*dth))**2 + (an3*dzc)**2)
       else
          dl = -rd*(abs(an1)*dxc + abs(an2)*max(dth*sqrt(yc*(2d0 - yc)), 0.5d0*dth*dth) + abs(an3)*dzc)
       end if
    end if
  end function layer_thick

  function interp3(n1, n2, n, f, yw, yd, xq, yq, zq, rdx, rdz) result(val)
    !$acc routine seq
    integer, value :: n1, n2, n
    real(rp), intent(in) :: f(n1,n2,n)
    real(dp), intent(in) :: yw(n), yd(4,n)
    real(dp), value :: xq, yq, zq, rdx, rdz
    real(dp) :: val
    val = interp3o(n1, n2, n, f, yw, yd, xq, yq, zq, rdx, rdz, 0, 0, 0)
  end function interp3

  ! Cubic interpolation on 4 x 4 x 4 nodes.  ox, oy, oz = 0: the stencil is centred
  ! on the cell that contains the point; +-1: shifted by one node in that index
  ! direction (one-sided, used for probes next to an immersed wall so that the
  ! stencil holds no solid nodes).  rdx, rdz: 1/dx, 1/dz.
  function interp3o(n1, n2, n, f, yw, yd, xq, yq, zq, rdx, rdz, ox, oy, oz) result(val)
    !$acc routine seq
    integer, value :: n1, n2, n, ox, oy, oz
    real(rp), intent(in) :: f(n1,n2,n)
    real(dp), intent(in) :: yw(n), yd(4,n)
    real(dp), value :: xq, yq, zq, rdx, rdz
    real(dp) :: val, wx(4), wz(4), wy(4)
    integer :: ia(4), ka(4), j0
    call stencil3(n1, n2, n, yw, yd, xq, yq, zq, rdx, rdz, ox, oy, oz, ia, ka, j0, wx, wy, wz)
    val = stencil_val(n1, n2, n, f, ia, ka, j0, wx, wy, wz)
  end function interp3o

  ! Nodes and weights of the cubic interpolation at (xq,yq,zq): x nodes ia, z nodes
  ! ka (periodic), y nodes j0..j0+3.  One stencil serves all fields at that point.
  ! Written without divisions (slow in double precision on the GPU): rdx, rdz are
  ! the reciprocal spacings, yd(c,j0) = 1/prod_{m/=c}(yw(j0+c-1) - yw(j0+m-1)) from
  ! stencil_table.
  subroutine stencil3(n1, n2, n, yw, yd, xq, yq, zq, rdx, rdz, ox, oy, oz, ia, ka, j0, wx, wy, wz)
    !$acc routine seq
    integer, value :: n1, n2, n, ox, oy, oz
    real(dp), intent(in) :: yw(n), yd(4,n)
    real(dp), value :: xq, yq, zq, rdx, rdz
    integer, intent(out) :: ia(4), ka(4), j0
    real(dp), intent(out) :: wx(4), wy(4), wz(4)
    real(dp), parameter :: c6 = 1d0/6d0
    real(dp) :: tx, tz, sxq, szq, yc, e1, e2, e3, e4
    integer :: i0, k0, j, a
    ! cell index and local coordinate 0 <= t < 1.  Written with int() and a
    ! correction, and separate variables for the scaled coordinate and the
    ! fraction: the form  t = xq/dx1; i0 = floor(t); t = t - i0  gave wrong
    ! weights on the GPU with nvfortran 25.9 (correct on the host).
    sxq = xq*rdx
    i0 = int(sxq)
    if (real(i0,dp) > sxq) i0 = i0 - 1
    tx = sxq - real(i0,dp)
    ! Lagrange weights on the nodes -1+ox, ox, 1+ox, 2+ox
    e1 = tx - real(ox-1,dp); e2 = tx - real(ox,dp); e3 = tx - real(ox+1,dp); e4 = tx - real(ox+2,dp)
    wx(1) = -e2*e3*e4*c6;      wx(2) = e1*e3*e4*0.5d0
    wx(3) = -e1*e2*e4*0.5d0;   wx(4) = e1*e2*e3*c6
    szq = zq*rdz
    k0 = int(szq)
    if (real(k0,dp) > szq) k0 = k0 - 1
    tz = szq - real(k0,dp)
    e1 = tz - real(oz-1,dp); e2 = tz - real(oz,dp); e3 = tz - real(oz+1,dp); e4 = tz - real(oz+2,dp)
    wz(1) = -e2*e3*e4*c6;      wz(2) = e1*e3*e4*0.5d0
    wz(3) = -e1*e2*e4*0.5d0;   wz(4) = e1*e2*e3*c6
    do a = 1, 4
       ia(a) = modulo(i0 - 2 + a + ox, n1) + 1
       ka(a) = modulo(k0 - 2 + a + oz, n2) + 1
    end do
    ! last node j <= n-1 with yw(j) >= yc (yw decreases with the index): estimate from
    ! the Chebyshev points yw = 1 + cos(pi (j-1)/(n-1)) (single precision is enough),
    ! then corrected with the table
    yc = min(max(yq, 0d0), 2d0)
    j = int(acos(real(yc - 1d0, kind(1.0)))*(real(n-1)/3.14159265)) + 1
    j = min(max(j, 1), n-1)
    do while (j > 1 .and. yw(j) < yc)
       j = j - 1
    end do
    do while (j < n-1 .and. yw(j+1) >= yc)
       j = j + 1
    end do
    j0 = min(max(j-1+oy, 1), n-3)
    e1 = yc - yw(j0); e2 = yc - yw(j0+1); e3 = yc - yw(j0+2); e4 = yc - yw(j0+3)
    wy(1) = e2*e3*e4*yd(1,j0); wy(2) = e1*e3*e4*yd(2,j0)
    wy(3) = e1*e2*e4*yd(3,j0); wy(4) = e1*e2*e3*yd(4,j0)
  end subroutine stencil3

  ! the same with weights in the precision of the field (lists of ibm_list)
  function stencil_valr(n1, n2, n, f, ia, ka, j0, wx, wy, wz) result(sv)
    !$acc routine seq
    integer, value :: n1, n2, n, j0
    real(rp), intent(in) :: f(n1,n2,n)
    integer, intent(in) :: ia(4), ka(4)
    real(rp), intent(in) :: wx(4), wy(4), wz(4)
    real(rp) :: sv, sx, sz
    integer :: a, b, c
    sv = 0
    do c = 1, 4
       sz = 0
       do b = 1, 4
          sx = 0
          do a = 1, 4
             sx = sx + wx(a)*f(ia(a),ka(b),j0+c-1)
          end do
          sz = sz + wz(b)*sx
       end do
       sv = sv + wy(c)*sz
    end do
  end function stencil_valr

  !=====================================================================
  ! List of the points of the forcing layer for rgh_smooth = 4 with two
  ! probes and the fit through zero at the wall (rgh_np = 2, rgh_kw < 0):
  ! stencils of the probes and coefficients of the target (the geometry
  ! part of the kernel in nonlin, see there for the meaning; computed on
  ! the host once).  With c1 = 2 f1 - f2/2, c2 = f2/2 - f1:
  !   lco  1.. 3 : uex = a1 c1 + a2 c2 + a3 (c2.n) n
  !        4.. 6 : uin = b1 c1 + b2 c2 + b3 (c2.n) n
  !        7.. 9 : (W ue)''          (ffa)
  !       10..12 : (W' int ue)''     (ffb)
  !       13, 14 : W, W'
  !       15..17 : -W' (d/delta) grad(delta)
  !       18..20 : normal
  !=====================================================================
  subroutine ibm_list()
    integer :: x, zp, yg, i, k, xa, xb, za, zb, ja, jb, os1(3), osk(3), ia(4), ka(4), j0, ip
    real(dp) :: dep, dl, dxc, dzc, dthe, dxp, dzp, rdxp, rdzp, xf, yf, zf, hpv, hx, hy, hz, ax, ay, az, hs
    real(dp) :: etal, wgt, wgd, wg2, wg3, rr, r2, et2, w2, w2a, w2b, rq, q0, q1, q2, qi, dq0, dq1, dq2, dqi, s2
    real(dp) :: a1, a2, a3, b1, b2, b3, d1, d2, d3, e1, e2, e3, gd1, gd2, gd3, wx(4), wy(4), wz(4), n1, n2, n3
    logical :: lbad
    integer :: nbad
    lfast = rgh_list .and. rough .and. rough_mode == 2 .and. rgh_smooth == 4 .and. rgh_np == 2 .and. rgh_kw < 0d0
    nact = 0
    if (lfast) nact = count(sdf <= 0d0 .and. -sdf < dlr)
    allocate(lpt(3,max(nact,1)), lsi(18,max(nact,1)), lsw(24,max(nact,1)), lco(20,max(nact,1)))
    lpt = 1; lsi = 1; lsw = 0; lco = 0
    if (.not. lfast) return
    dxc = xl/real(nx,dp); dzc = zl/real(nz,dp); dthe = pi/real(ny-1,dp)
    dxp = xl/real(nxp,dp); dzp = zl/real(nzp,dp); rdxp = 1d0/dxp; rdzp = 1d0/dzp
    s2 = 1d0; if (rgh_ext == 0 .or. rgh_ext == 2) s2 = -1d0
    i = 0
    nbad = 0
    do yg = 1, ny
       do zp = 1, nzp
          do x = 1, nxp
             if (.not. (sdf(x,zp,yg) <= 0d0 .and. -sdf(x,zp,yg) < dlr(x,zp,yg))) cycle
             i = i + 1
             dep = -sdf(x,zp,yg); dl = dlr(x,zp,yg)
             n1 = snx(x,zp,yg); n2 = sny(x,zp,yg); n3 = snz(x,zp,yg)
             xf = real(x-1,dp)*dxp + dep*n1; yf = ywall(yg) + dep*n2; zf = real(zp-1,dp)*dzp + dep*n3
             if (rgh_hp > 0d0) then
                hpv = rgh_hp
             else if (rgh_hp < 0d0) then
                hpv = layer_thick(rgh_hp, n1, n2, n3, yf, dxc, dzc, dthe, rgh_lnorm)
             else
                hpv = dl/real(max(rgh_np,1),dp)
             end if
             hx = hpv*n1; hy = hpv*n2; hz = hpv*n3
             ! one-sided stencils for probes closer to the wall than two interpolation cells
             ay = min(max(yf, 0d0), 2d0)
             ay = abs(n2)*max(dthe*sqrt(ay*(2d0 - ay)), 0.5d0*dthe*dthe)
             ax = abs(n1)*dxp; az = abs(n3)*dzp
             hs = ax + ay + az
             os1 = 0
             if (ax > 0.1d0*hs) os1(1) = nint(sign(1d0, n1))
             if (ay > 0.1d0*hs) os1(2) = -nint(sign(1d0, n2))
             if (az > 0.1d0*hs) os1(3) = nint(sign(1d0, n3))
             osk = 0
             if (hpv < 2d0*hs) osk = os1
             call stencil3(nxp, nzp, ny, ywall, ydi, xf + hx, yf + hy, zf + hz, rdxp, rdzp, osk(1), osk(2), osk(3), ia, ka, j0, wx, wy, wz)
             lsi(1:4,i) = ia; lsi(5:8,i) = ka; lsi(9,i) = j0
             lsw(1:4,i) = real(wx,rp); lsw(5:8,i) = real(wy,rp); lsw(9:12,i) = real(wz,rp)
             lbad = probe_bad(hpv)
             if (hpv >= hs) osk = 0
             call stencil3(nxp, nzp, ny, ywall, ydi, xf + 2d0*hx, yf + 2d0*hy, zf + 2d0*hz, rdxp, rdzp, osk(1), osk(2), osk(3), ia, ka, j0, wx, wy, wz)
             lsi(10:13,i) = ia; lsi(14:17,i) = ka; lsi(18,i) = j0
             lsw(13:16,i) = real(wx,rp); lsw(17:20,i) = real(wy,rp); lsw(21:24,i) = real(wz,rp)
             lbad = lbad .or. probe_bad(2d0*hpv)
             ! cutoff W(eta) and its derivatives with respect to the depth
             etal = dep/dl
             if (rgh_cut == 1) then
                wgt = (1d0 - etal)**3
                wgd = -3d0*(1d0 - etal)**2/dl
                wg2 = 6d0*(1d0 - etal)/dl**2
                wg3 = -6d0/dl**3
             else
                wgt = 1d0 - etal**3*(10d0 - 15d0*etal + 6d0*etal**2)
                wgd = -30d0*etal**2*(1d0 - etal)**2/dl
                wg2 = -60d0*etal*(1d0 - etal)*(1d0 - 2d0*etal)/dl**2
                wg3 = -60d0*(1d0 - 6d0*etal*(1d0 - etal))/dl**3
             end if
             rr = dep/hpv
             ! curvature term rho^2 W2 of the continuation (q0), its integral and derivatives
             if (rgh_th2 > 0d0 .and. rgh_th2*dl > 0d0) then
                r2 = rgh_th2*dl/hpv
                et2 = min(rr/r2, 1d0)
                w2 = 1d0 - et2**3*(10d0 - 15d0*et2 + 6d0*et2**2)
                w2a = -30d0*et2**2*(1d0 - et2)**2/r2
                w2b = -60d0*et2*(1d0 - et2)*(1d0 - 2d0*et2)/(r2*r2)
                rq = et2*r2
                q0 = rq*rq*w2
                q1 = 2d0*rq*w2 + rq*rq*w2a
                q2 = 2d0*w2 + 4d0*rq*w2a + rq*rq*w2b
                qi = r2**3*et2**3*(1d0/3d0 - et2**3*(5d0/3d0 - et2*(15d0/7d0 - 0.75d0*et2)))
             else
                q0 = rr*rr; q1 = 2d0*rr; q2 = 2d0; qi = rr**3/3d0
             end if
             dq0 = 0d0; dq1 = 0d0; dq2 = 0d0; dqi = 0d0
             if (rgh_ext == 3) then
                dq0 = 2d0*(rr*rr - q0); dq1 = 2d0*(2d0*rr - q1); dq2 = 2d0*(2d0 - q2); dqi = 2d0*(rr**3/3d0 - qi)
                q0 = rr*rr - dq0; q1 = 2d0*rr - dq1; q2 = 2d0 - dq2; qi = rr**3/3d0 - dqi
             end if
             a1 = -rr;                  a2 = q0;      a3 = dq0
             b1 = -0.5d0*hpv*rr*rr;     b2 = hpv*qi;  b3 = hpv*dqi
             d1 = -2d0*wgd/hpv + wg2*a1
             d2 = wgt*q2/(hpv*hpv) + 2d0*wgd*q1/hpv + wg2*q0
             d3 = wgt*dq2/(hpv*hpv) + 2d0*wgd*dq1/hpv + wg2*dq0
             e1 = -wgd/hpv + 2d0*wg2*a1 + wg3*b1
             e2 = wgd*q1/hpv + 2d0*wg2*q0 + wg3*b2
             e3 = wgd*dq1/hpv + 2d0*wg2*dq0 + wg3*hpv*dqi
             gd1 = 0d0; gd2 = 0d0; gd3 = 0d0
             if (rgh_delta < 0d0) then
                ! W = W(d/delta) varies along the surface with delta: wall-normal part of curl(W A)
                xa = modulo(x, nxp) + 1; xb = modulo(x - 2, nxp) + 1
                za = modulo(zp, nzp) + 1; zb = modulo(zp - 2, nzp) + 1
                ja = max(yg - 1, 1); jb = min(yg + 1, ny)
                gd1 = (dlr(xa,zp,yg) - dlr(xb,zp,yg))*(0.5d0*rdxp)
                gd3 = (dlr(x,za,yg) - dlr(x,zb,yg))*(0.5d0*rdzp)
                gd2 = (dlr(x,zp,ja) - dlr(x,zp,jb))/(ywall(ja) - ywall(jb))
             end if
             lpt(1,i) = x; lpt(2,i) = zp; lpt(3,i) = yg
             lco(1,i) = real(a1,rp); lco(2,i) = real(s2*a2,rp); lco(3,i) = real(s2*a3,rp)
             lco(4,i) = real(b1,rp); lco(5,i) = real(s2*b2,rp); lco(6,i) = real(s2*b3,rp)
             lco(7,i) = real(d1,rp); lco(8,i) = real(s2*d2,rp); lco(9,i) = real(s2*d3,rp)
             lco(10,i) = real(e1,rp); lco(11,i) = real(s2*e2,rp); lco(12,i) = real(s2*e3,rp)
             lco(13,i) = real(wgt,rp); lco(14,i) = real(wgd,rp)
             lco(15,i) = real(-wgd*etal*gd1,rp); lco(16,i) = real(-wgd*etal*gd2,rp); lco(17,i) = real(-wgd*etal*gd3,rp)
             lco(18,i) = real(n1,rp); lco(19,i) = real(n2,rp); lco(20,i) = real(n3,rp)
             if (lbad) then
                ! the probes of this point reach another wall (see probe_bad): no continuation,
                ! all components are forced to zero (no normal: the full error gets both gains)
                lco(:,i) = 0
                nbad = nbad + 1
             end if
          end do
       end do
    end do
    write(*,'(a,i10,a,f6.3,a)') ' Forcing layer        : ', nact, ' points (', real(nact,dp)/real(nxp*nzp,dp)/real(ny,dp), ' of the grid), list kernel'
    if (nbad > 0) write(*,'(a,i10,a,f6.3,a)') '                        ', nbad, ' points (', real(nbad,dp)/real(max(nact,1),dp), &
       ' of the layer) with probes reaching another wall: zero target'
  contains
    ! A probe is unusable if it lies nearer to another part of the surface than to the foot point
    ! (distance dist along the normal), or if its interpolation stencil contains solid points
    ! of another wall (normal n_q.n < rgh_pcos): opposite side of a crevice or of a thin ridge.
    ! The continuation velocities there depend on probes on this side and vice versa, a loop
    ! which amplifies; it occurs where the surface has features of a few grid cells.
    logical function probe_bad(dist)
      real(dp), intent(in) :: dist
      integer :: a, b, c
      real(dp) :: w, s, sd
      probe_bad = .false.
      if (rgh_pcos < -1d0) return
      sd = 0d0
      do c = 1, 4
         do b = 1, 4
            do a = 1, 4
               w = wx(a)*wy(c)*wz(b)
               s = sdf(ia(a),ka(b),j0+c-1)
               sd = sd + w*s
               if (s <= 0d0 .and. abs(w) > 1d-3) then
                  if (snx(ia(a),ka(b),j0+c-1)*n1 + sny(ia(a),ka(b),j0+c-1)*n2 + snz(ia(a),ka(b),j0+c-1)*n3 < rgh_pcos) probe_bad = .true.
               end if
            end do
         end do
      end do
      if (sd < 0.5d0*dist) probe_bad = .true.
    end function probe_bad
  end subroutine ibm_list

  subroutine stencil_table(n, yw, yd)
    integer, intent(in) :: n
    real(dp), intent(in) :: yw(n)
    real(dp), intent(out) :: yd(4,n)
    integer :: j0, c, m
    real(dp) :: w
    yd = 0d0
    do j0 = 1, n-3
       do c = 1, 4
          w = 1d0
          do m = 1, 4
             if (m /= c) w = w*(yw(j0+c-1) - yw(j0+m-1))
          end do
          yd(c,j0) = 1d0/w
       end do
    end do
  end subroutine stencil_table

  function stencil_val(n1, n2, n, f, ia, ka, j0, wx, wy, wz) result(val)
    !$acc routine seq
    integer, value :: n1, n2, n, j0
    real(rp), intent(in) :: f(n1,n2,n)
    integer, intent(in) :: ia(4), ka(4)
    real(dp), intent(in) :: wx(4), wy(4), wz(4)
    real(dp) :: val
    real(rp) :: sx, sz, sv, vx(4), vz(4)       ! sums in the precision of the field
    integer :: a, b, c
    do a = 1, 4
       vx(a) = real(wx(a),rp); vz(a) = real(wz(a),rp)
    end do
    sv = 0
    do c = 1, 4
       sz = 0
       do b = 1, 4
          sx = 0
          do a = 1, 4
             sx = sx + vx(a)*f(ia(a),ka(b),j0+c-1)
          end do
          sz = sz + vz(b)*sx
       end do
       sv = sv + real(wy(c),rp)*sz
    end do
    val = sv
  end function stencil_val

  !=====================================================================
  ! Nonlinear term (nonlinbl.f).
  !   On exit u(:,:,:,i) = FFT of H_i = (u x omega)_i, th = FFT of
  !   H_theta = -u.grad(theta) + source_u*u ; both multiplied by nxp*nzp.
  !   cfl_only=.true.: only the CFL number is computed, nothing is changed.
  !   cflp = max(|u|/dx + |v|/dy + |w|/dz) if do_cfl
  !   With rough=.true. the immersed-boundary roughness force of blaq's
  !   locf.f (loctyp 9) is added to H and H_theta.
  !=====================================================================
  subroutine nonlin(do_cfl, cflp, do_stat, cfl_only, dtint)
    logical, intent(in) :: do_cfl, do_stat, cfl_only
    real(dp), intent(inout) :: cflp
    real(dp), intent(in) :: dtint            ! an+bn of the previous substep (roughness integral)
    integer :: yg, idx, nhit, rep, k, iup, ldr
    real(dp) :: yc, amp1, sfac, sfn, dep, tgt, xq, yq, zq, dxp, dzp, rtaui
    real(dp) :: um1, um2, um3, un, e1, e2, e3, tw, tm, ampc
    real(dp) :: etal, wgt, dnx, dny, dnz, sg, rk, hp, xf, yf, zf, hx, hy, hz, gh, f1, f2, f3, c2, c3, rr
    integer :: own, oth, ip, ks
    logical :: ldir, lcht, lfl, lso, lmsk, lnad, lint
    real(dp) :: gic, gi0, rdxp, rdzp
    real(rp) :: vu1, vu2, vu3, vo1, vo2, vo3, rot2r
    real(rp) :: amp1r, amp2r, ffvr, gn1r, gni1r, g1, g2, c1r(3), c2r(3), cn, uxr(3), uir(3), far(3), fbr(3), r1, r2n, r3, tr(3), er(3), eir(3), q
    real(dp) :: ck, cc, cq, xg, xgl, fg0, fgl
    real(dp) :: hpv, wgd, c1, uex(3), uin(3), s2, dl, dxc, dzc, dthe, wg2, wg3, ue1, ue2, ffa(3), ffb(3), ffv, i1, i2, i3, gn1, gni1
    real(dp) :: hs, ax, ay, az, f0, c0, c0v(3), r2, w2, w2a, w2b, rq, q0, q1, q2, qi, et2, gd1, gd2, gd3, dq0, dq1, dq2, dqi, c2v(3)
    integer :: xa, xb, za, zb, ja, jb
    integer :: os1(3), osk(3)
    integer :: si(4,4), sk(4,4), sj(4)       ! interpolation stencils of up to four points
    real(dp) :: swx(4,4), swy(4,4), swz(4,4)
    integer :: y0, nyl, i, is, x, zp, j, z
    real(dp) :: dxi, dzi, cmax, uu, vv, ww, o1, o2, o3, rot2, src, srcc
    real(dp) :: s1, s2, s3, s4, s5, s6, s7, s8, s9, t1, t2, t3, t4, t5, rnorm, tt

    dxi = real(nx-2,dp)/xl
    dzi = real(nz-2,dp)/zl
    rot2 = 2d0*rot
    rot2r = real(rot2,rp)
    rnorm = 1d0/(real(nxp,dp)*real(nzp,dp))
    cmax = 0d0
    amp1 = 0.5d0*rgh_ampl
    rtaui = 0d0
    ampc = amp1
    if (cht_gain >= 0d0) ampc = cht_gain
    ! integral gain of the temperature coupling: by default that of the velocity forcing if the
    ! integral has a leak, none otherwise (without a leak the coupled fields drift)
    gi0 = cht_gain_i
    if (gi0 < 0d0) then
       gi0 = 0d0; if (rgh_tau > 0d0) gi0 = rgh_ampl2
    end if
    if (rgh_tau > 0d0) rtaui = 1d0/rgh_tau
    s2 = 1d0; if (rgh_ext == 0 .or. rgh_ext == 2) s2 = -1d0
    ffv = rgh_ff/re
    gn1 = 1d0 - rgh_gn; gni1 = 1d0 - rgh_gni
    if (rgh_gni < 0d0) then              ! default: normal part without integral term for rgh_smooth = 4
       gni1 = 0d0; if (rgh_smooth == 4) gni1 = 1d0
    end if
    if (rgh_nfree) then
       gn1 = 1d0; gni1 = 1d0
    end if
    dxc = xl/real(nx,dp); dzc = zl/real(nz,dp); dthe = pi/real(ny-1,dp)
    ldr = nxp*nzp
    dxp = xl/real(nxp,dp); dzp = zl/real(nzp,dp)
    rdxp = 1d0/dxp; rdzp = 1d0/dzp

    call ptic()
    do y0 = 0, ny-1, nyb
       nyl = min(nyb, ny-y0)

       ! velocities -> physical space
       do i = 1, 3
          call fill_cb(u(1,1,1,i), y0, nyl, 0)
          call fft_b2d(cb, ru(1,1,1,i))
       end do

       if (do_cfl) then
          ! rgh_adv = .false.: the velocity inside an immersed body is a continuation without
          ! physical meaning, which the forcing holds; it gets no nonlinear term (below) and
          ! does not limit the time step
          lnad = rough .and. rough_mode == 2 .and. .not. rgh_adv
          !$acc parallel loop collapse(3) present(ru, dyi, sdf) reduction(max:cmax)
          do j = 1, nyl
             do zp = 1, nzp
                do x = 1, nxp
                   if (lnad) then
                      if (sdf(x,zp,y0+j) <= 0d0) cycle
                   end if
                   cmax = max(cmax, abs(ru(x,zp,j,1))*dxi + abs(ru(x,zp,j,2))*dyi(y0+j) &
                                  + abs(ru(x,zp,j,3))*dzi)
                end do
             end do
          end do
       end if
       if (cfl_only) cycle

       ! vorticities -> physical space; omy = i*beta*u - i*alfa*w
       call fill_cb(omx, y0, nyl, 0)
       call fft_b2d(cb, rom(1,1,1,1))
       !$acc parallel loop collapse(3) present(u, cb, alfa, beta) private(z)
       do j = 1, nyb
          do zp = 1, nzp
             do x = 1, nxh
                z = 0
                if (zp <= nz/2) then
                   z = zp
                else if (zp >= nzp-nz/2+2) then
                   z = zp - (nzp-nz)
                end if
                if (z == 0 .or. x > nkx .or. j > nyl) then
                   cb(x,zp,j) = 0d0
                else
                   cb(x,zp,j) = iu*beta(z)*u(x,z,y0+j,1) - iu*alfa(x)*u(x,z,y0+j,3)
                end if
             end do
          end do
       end do
       call fft_b2d(cb, rom(1,1,1,2))
       call fill_cb(omz, y0, nyl, 0)
       call fft_b2d(cb, rom(1,1,1,3))

       ! statistics of the velocity field (before it is overwritten)
       if (do_stat) then
          ! With an immersed boundary given by a signed distance the sums run over the fluid
          ! points only (stat_mask): the result is the average over the whole plane with zero
          ! in the solid; divided by the fluid fraction of the plane it is the fluid average.
          lmsk = stat_mask .and. rough .and. rough_mode == 2
          !$acc parallel loop gang present(ru, stat, sdf) private(s1,s2,s3,s4,s5,s6,s7,s8,s9)
          do j = 1, nyl
             s1 = 0; s2 = 0; s3 = 0; s4 = 0; s5 = 0; s6 = 0; s7 = 0; s8 = 0; s9 = 0
             !$acc loop vector collapse(2) reduction(+:s1,s2,s3,s4,s5,s6,s7,s8,s9)
             do zp = 1, nzp
                do x = 1, nxp
                   uu = ru(x,zp,j,1); vv = ru(x,zp,j,2); ww = ru(x,zp,j,3)
                   if (lmsk) then
                      if (sdf(x,zp,y0+j) <= 0d0) then
                         uu = 0d0; vv = 0d0; ww = 0d0
                      end if
                   end if
                   s1 = s1 + uu; s2 = s2 + vv; s3 = s3 + ww
                   s4 = s4 + uu*uu; s5 = s5 + vv*vv; s6 = s6 + ww*ww
                   s7 = s7 + uu*vv; s8 = s8 + uu*ww; s9 = s9 + vv*ww
                end do
             end do
             stat(y0+j,1) = stat(y0+j,1) + s1*rnorm
             stat(y0+j,2) = stat(y0+j,2) + s2*rnorm
             stat(y0+j,3) = stat(y0+j,3) + s3*rnorm
             stat(y0+j,4) = stat(y0+j,4) + s4*rnorm
             stat(y0+j,5) = stat(y0+j,5) + s5*rnorm
             stat(y0+j,6) = stat(y0+j,6) + s6*rnorm
             stat(y0+j,7) = stat(y0+j,7) + s7*rnorm
             stat(y0+j,8) = stat(y0+j,8) + s8*rnorm
             stat(y0+j,9) = stat(y0+j,9) + s9*rnorm
          end do
       end if

       ! H = u x (omega + 2*rot*e_z)   (rotational form), stored in rom
       lnad = rough .and. rough_mode == 2 .and. .not. rgh_adv
       !$acc parallel loop collapse(3) present(ru, rom, sdf) private(vu1, vu2, vu3, vo1, vo2, vo3)
       do j = 1, nyl
          do zp = 1, nzp
             do x = 1, nxp
                vu1 = ru(x,zp,j,1); vu2 = ru(x,zp,j,2); vu3 = ru(x,zp,j,3)
                vo1 = rom(x,zp,j,1); vo2 = rom(x,zp,j,2); vo3 = rom(x,zp,j,3) + rot2r
                rom(x,zp,j,1) = vu2*vo3 - vu3*vo2
                rom(x,zp,j,2) = vu3*vo1 - vu1*vo3
                rom(x,zp,j,3) = vu1*vo2 - vu2*vo1
                if (lnad) then
                   if (sdf(x,zp,y0+j) <= 0d0) then
                      rom(x,zp,j,1) = 0; rom(x,zp,j,2) = 0; rom(x,zp,j,3) = 0
                   end if
                end if
             end do
          end do
       end do

       ! immersed-boundary roughness force on the velocities (locf.f, loctyp 9)
       call ptoc(4)
       if (rough .and. rough_mode == 2) then
          ! mirror forcing with a signed distance function (rough_mode 2)
          !$acc parallel loop collapse(3) present(ru, rom, sdf, snx, sny, snz, rint, ywall, ydi, dlr) &
          !$acc   private(yg,k,sfac,sfn,dep,xq,yq,zq,um1,um2,um3,un,t1,t2,t3,e1,e2,e3, &
          !$acc           xf,yf,zf,hx,hy,hz,etal,wgt,wgd,rr,f1,f2,f3,c1,c2,c3,uex,uin,dl,hpv,wg2,wg3,ue1,ue2,ffa,ffb,i1,i2,i3,hs,ax,ay,az,os1,osk,f0, &
          !$acc           si,sk,sj,swx,swy,swz, &
          !$acc           c0,c0v,r2,w2,w2a,w2b,rq,q0,q1,q2,qi,et2,gd1,gd2,gd3,dq0,dq1,dq2,dqi,c2v,xa,xb,za,zb,ja,jb)
          do j = 1, nyl
             do zp = 1, nzp
                do x = 1, nxp
                   yg = y0 + j
                   if (sdf(x,zp,yg) <= 0d0 .and. .not. (lfast .and. -sdf(x,zp,yg) < dlr(x,zp,yg))) then
                      dep = -sdf(x,zp,yg)
                      t1 = 0d0; t2 = 0d0; t3 = 0d0
                      ffa(1) = 0d0; ffa(2) = 0d0; ffa(3) = 0d0
                      dl = dlr(x,zp,yg)
                      if (dep < dl .and. rgh_smooth == 4) then
                         ! Continuation of the fluid velocity into the solid along the
                         ! normal: g(n) = a n + b n^2 + c n^3 through g(0) = 0 and the
                         ! probes g(k hp), k = 1..rgh_np (n > 0 in the fluid), each
                         ! Cartesian component separately; at depth d: ue = g(-d).
                         ! This approximates the analytic continuation, which is
                         ! solenoidal.  It is cut off inside the layer as
                         !   target = W ue + (W'/delta) * tangential part of int_0^d ue dd'
                         ! (= curl(W A) with the vector potential A = int ue x n dd'),
                         ! which keeps it solenoidal (exactly so for two-dimensional
                         ! surfaces) and without net flux along the wall inside the layer.
                         xf = real(x-1,dp)*dxp  + dep*snx(x,zp,yg)
                         yf = ywall(yg)         + dep*sny(x,zp,yg)
                         zf = real(zp-1,dp)*dzp + dep*snz(x,zp,yg)
                         if (rgh_hp > 0d0) then
                            hpv = rgh_hp
                         else if (rgh_hp < 0d0) then
                            ! in grid cells along the normal, as the layer thickness
                            hpv = layer_thick(rgh_hp, snx(x,zp,yg), sny(x,zp,yg), snz(x,zp,yg), yf, dxc, dzc, dthe, rgh_lnorm)
                         else
                            hpv = dl/real(max(rgh_np,1),dp)
                         end if
                         hx = hpv*snx(x,zp,yg); hy = hpv*sny(x,zp,yg); hz = hpv*snz(x,zp,yg)
                         ! A probe closer to the wall than two interpolation cells (measured
                         ! along the normal, hs = one cell) is interpolated with the stencil
                         ! shifted towards the fluid, so that it holds no forced solid nodes:
                         ! those depend on the probes themselves, and the extrapolation into
                         ! the layer amplifies this feedback.  (y decreases with the index.)
                         ay = min(max(yf, 0d0), 2d0)
                         ay = abs(sny(x,zp,yg))*max(dthe*sqrt(ay*(2d0 - ay)), 0.5d0*dthe*dthe)
                         ax = abs(snx(x,zp,yg))*dxp; az = abs(snz(x,zp,yg))*dzp
                         hs = ax + ay + az
                         os1(1) = 0; os1(2) = 0; os1(3) = 0
                         if (ax > 0.1d0*hs) os1(1) = nint(sign(1d0, snx(x,zp,yg)))
                         if (ay > 0.1d0*hs) os1(2) = -nint(sign(1d0, sny(x,zp,yg)))
                         if (az > 0.1d0*hs) os1(3) = nint(sign(1d0, snz(x,zp,yg)))
                         etal = dep/dl
                         if (rgh_cut == 1) then
                            wgt = (1d0 - etal)**3
                            wgd = -3d0*(1d0 - etal)**2/dl
                            wg2 = 6d0*(1d0 - etal)/dl**2
                            wg3 = -6d0/dl**3
                         else
                            wgt = 1d0 - etal**3*(10d0 - 15d0*etal + 6d0*etal**2)
                            wgd = -30d0*etal**2*(1d0 - etal)**2/dl
                            wg2 = -60d0*etal*(1d0 - etal)*(1d0 - 2d0*etal)/dl**2
                            wg3 = -60d0*(1d0 - 6d0*etal*(1d0 - etal))/dl**3
                         end if
                         rr = dep/hpv
                         ! The curvature term c2 rho^2 of the continuation may be confined to
                         ! the upper part d < rgh_th2*delta of the layer by its own cutoff W2
                         ! (same shape as the quintic W): next to the wall the target then
                         ! still continues the fluid velocity with its curvature, deeper it is
                         ! the bounded linear extension -c1 rho.
                         if (rgh_th2 > 0d0 .and. rgh_th2*dl > 0d0) then
                            r2 = rgh_th2*dl/hpv
                            et2 = min(rr/r2, 1d0)
                            w2 = 1d0 - et2**3*(10d0 - 15d0*et2 + 6d0*et2**2)
                            w2a = -30d0*et2**2*(1d0 - et2)**2/r2
                            w2b = -60d0*et2*(1d0 - et2)*(1d0 - 2d0*et2)/(r2*r2)
                            rq = et2*r2
                            q0 = rq*rq*w2
                            q1 = 2d0*rq*w2 + rq*rq*w2a
                            q2 = 2d0*w2 + 4d0*rq*w2a + rq*rq*w2b
                            qi = r2**3*et2**3*(1d0/3d0 - et2**3*(5d0/3d0 - et2*(15d0/7d0 - 0.75d0*et2)))
                         else
                            q0 = rr*rr; q1 = 2d0*rr; q2 = 2d0; qi = rr**3/3d0
                         end if
                         dq0 = 0d0; dq1 = 0d0; dq2 = 0d0; dqi = 0d0
                         if (rgh_ext == 3) then
                            ! continuation next to the wall changing into the mirror image below
                            ! d = rgh_th2*delta: the curvature term of the tangential part is
                            ! c2 rho^2 (2 W2 - 1), that of the normal part stays c2 rho^2 (the
                            ! difference dq is added to the normal part after the fit)
                            dq0 = 2d0*(rr*rr - q0); dq1 = 2d0*(2d0*rr - q1); dq2 = 2d0*(2d0 - q2); dqi = 2d0*(rr**3/3d0 - qi)
                            q0 = rr*rr - dq0; q1 = 2d0*rr - dq1; q2 = 2d0 - dq2; qi = rr**3/3d0 - dqi
                         end if
                         ! interpolation stencils of the probes (the same for the three components)
                         osk(1) = 0; osk(2) = 0; osk(3) = 0
                         if (hpv < 2d0*hs) then
                            osk(1) = os1(1); osk(2) = os1(2); osk(3) = os1(3)
                         end if
                         call stencil3(nxp, nzp, ny, ywall, ydi, xf + hx, yf + hy, zf + hz, rdxp, rdzp, osk(1), osk(2), osk(3), &
                                       si(1,1), sk(1,1), sj(1), swx(1,1), swy(1,1), swz(1,1))
                         if (hpv >= hs) then
                            osk(1) = 0; osk(2) = 0; osk(3) = 0
                         end if
                         if (rgh_np >= 2) call stencil3(nxp, nzp, ny, ywall, ydi, xf + 2d0*hx, yf + 2d0*hy, zf + 2d0*hz, rdxp, rdzp, &
                                       osk(1), osk(2), osk(3), si(1,2), sk(1,2), sj(2), swx(1,2), swy(1,2), swz(1,2))
                         if (3d0*hpv >= 2d0*hs) then
                            osk(1) = 0; osk(2) = 0; osk(3) = 0
                         end if
                         if (rgh_np >= 3) call stencil3(nxp, nzp, ny, ywall, ydi, xf + 3d0*hx, yf + 3d0*hy, zf + 3d0*hz, rdxp, rdzp, &
                                       osk(1), osk(2), osk(3), si(1,3), sk(1,3), sj(3), swx(1,3), swy(1,3), swz(1,3))
                         if (rgh_kw >= 0d0) call stencil3(nxp, nzp, ny, ywall, ydi, xf, yf, zf, rdxp, rdzp, os1(1), os1(2), os1(3), &
                                       si(1,4), sk(1,4), sj(4), swx(1,4), swy(1,4), swz(1,4))
                         !$acc loop seq
                         do k = 1, 3
                            f1 = stencil_val(nxp, nzp, ny, ru(1,1,1,k), si(1,1), sk(1,1), sj(1), swx(1,1), swy(1,1), swz(1,1))
                            f2 = 0d0; f3 = 0d0
                            if (rgh_np >= 2) f2 = stencil_val(nxp, nzp, ny, ru(1,1,1,k), si(1,2), sk(1,2), sj(2), swx(1,2), swy(1,2), swz(1,2))
                            if (rgh_np >= 3) f3 = stencil_val(nxp, nzp, ny, ru(1,1,1,k), si(1,3), sk(1,3), sj(3), swx(1,3), swy(1,3), swz(1,3))
                            ! coefficients of g(n) = c1 (n/hp) + c2 (n/hp)^2 + c3 (n/hp)^3
                            if (rgh_kw < 0d0) then
                               ! fit through g(0) = 0
                               c0 = 0d0
                               if (rgh_np == 1) then
                                  c1 = f1; c2 = 0d0; c3 = 0d0
                               else if (rgh_np == 2) then
                                  c1 = 2d0*f1 - 0.5d0*f2; c2 = 0.5d0*f2 - f1; c3 = 0d0
                               else
                                  c1 = 3d0*f1 - 1.5d0*f2 + f3/3d0; c2 = -2.5d0*f1 + 2d0*f2 - 0.5d0*f3
                                  c3 = 0.5d0*f1 - 0.5d0*f2 + f3/6d0
                               end if
                            else
                               ! fit through the velocity f0 found at the wall (the residual
                               ! slip of the computed field): slope and curvature then do not
                               ! depend on the slip, which enters the target only as -kw f0.
                               ! (The fit through zero is equivalent to a slip term growing
                               ! with depth, -(1.5 rho + 0.5 rho^2) f0 for two probes, which
                               ! over-corrects strongly when the probes are close to the wall.)
                               f0 = stencil_val(nxp, nzp, ny, ru(1,1,1,k), si(1,4), sk(1,4), sj(4), swx(1,4), swy(1,4), swz(1,4))
                               c0 = -rgh_kw*f0
                               if (rgh_np == 1) then
                                  c1 = f1 - f0; c2 = 0d0; c3 = 0d0
                               else if (rgh_np == 2) then
                                  c1 = -1.5d0*f0 + 2d0*f1 - 0.5d0*f2; c2 = 0.5d0*f0 - f1 + 0.5d0*f2; c3 = 0d0
                               else
                                  c1 = (-11d0*f0 + 18d0*f1 - 9d0*f2 + 2d0*f3)/6d0
                                  c2 = (2d0*f0 - 5d0*f1 + 4d0*f2 - f3)/2d0
                                  c3 = (-f0 + 3d0*f1 - 3d0*f2 + f3)/6d0
                               end if
                            end if
                            c2 = s2*c2                                                ! s2 = -1: odd reflection -g(d)
                            c0v(k) = c0
                            c2v(k) = c2
                            ! g(-d) without the slip term; the quadratic term is rho^2 W2 (q0),
                            ! its integral qi and derivatives q1, q2
                            uex(k) = -rr*(c1 + rr*rr*c3) + c2*q0
                            uin(k) = hpv*(-rr*rr*(0.5d0*c1 + 0.25d0*rr*rr*c3) + c2*qi)   ! int_0^d g(-d') dd'
                            ! second derivative of the target along the normal:
                            !   (W ue)'' + tangential part of (W' int ue)''
                            ue1 = (-c1 - 3d0*rr*rr*c3 + c2*q1)/hpv                    ! d ue/dd
                            ue2 = (-6d0*rr*c3 + c2*q2)/(hpv*hpv)                      ! d2 ue/dd2
                            ffa(k) = wgt*ue2 + 2d0*wgd*ue1 + wg2*uex(k)
                            ffb(k) = wgd*ue1 + 2d0*wg2*uex(k) + wg3*uin(k)
                         end do
                         if (rgh_ext == 3) then
                            un = c2v(1)*snx(x,zp,yg) + c2v(2)*sny(x,zp,yg) + c2v(3)*snz(x,zp,yg)
                            gd1 = un*dq0; gd2 = un*hpv*dqi
                            uex(1) = uex(1) + gd1*snx(x,zp,yg); uex(2) = uex(2) + gd1*sny(x,zp,yg); uex(3) = uex(3) + gd1*snz(x,zp,yg)
                            uin(1) = uin(1) + gd2*snx(x,zp,yg); uin(2) = uin(2) + gd2*sny(x,zp,yg); uin(3) = uin(3) + gd2*snz(x,zp,yg)
                            gd1 = un*(wgt*dq2/(hpv*hpv) + 2d0*wgd*dq1/hpv + wg2*dq0)
                            gd2 = un*(wgd*dq1/hpv + 2d0*wg2*dq0 + wg3*hpv*dqi)
                            ffa(1) = ffa(1) + gd1*snx(x,zp,yg); ffa(2) = ffa(2) + gd1*sny(x,zp,yg); ffa(3) = ffa(3) + gd1*snz(x,zp,yg)
                            ffb(1) = ffb(1) + gd2*snx(x,zp,yg); ffb(2) = ffb(2) + gd2*sny(x,zp,yg); ffb(3) = ffb(3) + gd2*snz(x,zp,yg)
                         end if
                         if (rgh_ext == 2) then
                            ! mirror image: tangential part odd (done above, s2 = -1), normal
                            ! part even, i.e. the normal component of the odd reflection is
                            ! reversed; the mirror image of a solenoidal field is solenoidal
                            un = 2d0*(uex(1)*snx(x,zp,yg) + uex(2)*sny(x,zp,yg) + uex(3)*snz(x,zp,yg))
                            uex(1) = uex(1) - un*snx(x,zp,yg); uex(2) = uex(2) - un*sny(x,zp,yg); uex(3) = uex(3) - un*snz(x,zp,yg)
                            un = 2d0*(uin(1)*snx(x,zp,yg) + uin(2)*sny(x,zp,yg) + uin(3)*snz(x,zp,yg))
                            uin(1) = uin(1) - un*snx(x,zp,yg); uin(2) = uin(2) - un*sny(x,zp,yg); uin(3) = uin(3) - un*snz(x,zp,yg)
                            un = 2d0*(ffa(1)*snx(x,zp,yg) + ffa(2)*sny(x,zp,yg) + ffa(3)*snz(x,zp,yg))
                            ffa(1) = ffa(1) - un*snx(x,zp,yg); ffa(2) = ffa(2) - un*sny(x,zp,yg); ffa(3) = ffa(3) - un*snz(x,zp,yg)
                            un = 2d0*(ffb(1)*snx(x,zp,yg) + ffb(2)*sny(x,zp,yg) + ffb(3)*snz(x,zp,yg))
                            ffb(1) = ffb(1) - un*snx(x,zp,yg); ffb(2) = ffb(2) - un*sny(x,zp,yg); ffb(3) = ffb(3) - un*snz(x,zp,yg)
                         end if
                         !$acc loop seq
                         do k = 1, 3
                            ! slip term (constant along the normal)
                            uex(k) = uex(k) + c0v(k)
                            uin(k) = uin(k) + hpv*rr*c0v(k)
                            ffa(k) = ffa(k) + wg2*c0v(k)
                            ffb(k) = ffb(k) + (2d0*wg2 + wg3*hpv*rr)*c0v(k)
                         end do
                         un = ffb(1)*snx(x,zp,yg) + ffb(2)*sny(x,zp,yg) + ffb(3)*snz(x,zp,yg)
                         ffa(1) = ffa(1) + ffb(1) - un*snx(x,zp,yg)
                         ffa(2) = ffa(2) + ffb(2) - un*sny(x,zp,yg)
                         ffa(3) = ffa(3) + ffb(3) - un*snz(x,zp,yg)
                         un = uin(1)*snx(x,zp,yg) + uin(2)*sny(x,zp,yg) + uin(3)*snz(x,zp,yg)
                         t1 = wgt*uex(1) + wgd*(uin(1) - un*snx(x,zp,yg))
                         t2 = wgt*uex(2) + wgd*(uin(2) - un*sny(x,zp,yg))
                         t3 = wgt*uex(3) + wgd*(uin(3) - un*snz(x,zp,yg))
                         if (rgh_delta < 0d0) then
                            ! A layer thickness in grid cells varies along a curved surface (and
                            ! with the wall-normal grid).  W = W(d/delta) then also varies along
                            ! the surface, and curl(W A) has the additional wall-normal part
                            !   (int ue)_tangential . grad_s W,  grad_s W = -W' (d/delta) grad delta,
                            ! without which the target is not solenoidal.
                            xa = modulo(x, nxp) + 1; xb = modulo(x - 2, nxp) + 1
                            za = modulo(zp, nzp) + 1; zb = modulo(zp - 2, nzp) + 1
                            ja = max(yg - 1, 1); jb = min(yg + 1, ny)
                            gd1 = (dlr(xa,zp,yg) - dlr(xb,zp,yg))*(0.5d0*rdxp)
                            gd3 = (dlr(x,za,yg) - dlr(x,zb,yg))*(0.5d0*rdzp)
                            gd2 = (dlr(x,zp,ja) - dlr(x,zp,jb))/(ywall(ja) - ywall(jb))
                            gd1 = -wgd*etal*((uin(1) - un*snx(x,zp,yg))*gd1 + (uin(2) - un*sny(x,zp,yg))*gd2 &
                                           + (uin(3) - un*snz(x,zp,yg))*gd3)
                            t1 = t1 + gd1*snx(x,zp,yg); t2 = t2 + gd1*sny(x,zp,yg); t3 = t3 + gd1*snz(x,zp,yg)
                         end if
                      else if (dep < dl) then
                         sfac = smooth_s(dep/dl, rgh_smooth)
                         sfn  = smooth_n(dep/dl, rgh_smooth)
                         xq = real(x-1,dp)*dxp + 2d0*dep*snx(x,zp,yg)
                         yq = ywall(yg)        + 2d0*dep*sny(x,zp,yg)
                         zq = real(zp-1,dp)*dzp + 2d0*dep*snz(x,zp,yg)
                         um1 = interp3(nxp, nzp, ny, ru(1,1,1,1), ywall, ydi, xq, yq, zq, rdxp, rdzp)
                         um2 = interp3(nxp, nzp, ny, ru(1,1,1,2), ywall, ydi, xq, yq, zq, rdxp, rdzp)
                         um3 = interp3(nxp, nzp, ny, ru(1,1,1,3), ywall, ydi, xq, yq, zq, rdxp, rdzp)
                         ! normal and tangential parts of the velocity at the mirror point
                         un = um1*snx(x,zp,yg) + um2*sny(x,zp,yg) + um3*snz(x,zp,yg)
                         t1 = -sfac*(um1 - un*snx(x,zp,yg)) + sfn*un*snx(x,zp,yg)
                         t2 = -sfac*(um2 - un*sny(x,zp,yg)) + sfn*un*sny(x,zp,yg)
                         t3 = -sfac*(um3 - un*snz(x,zp,yg)) + sfn*un*snz(x,zp,yg)
                      end if
                      e1 = ru(x,zp,j,1) - t1; e2 = ru(x,zp,j,2) - t2; e3 = ru(x,zp,j,3) - t3
                      i1 = e1; i2 = e2; i3 = e3
                      if (dep < dl) then
                         ! wall-normal part of the error with its own gains (0: tangential forcing only)
                         un = e1*snx(x,zp,yg) + e2*sny(x,zp,yg) + e3*snz(x,zp,yg)
                         i1 = e1 - gni1*un*snx(x,zp,yg); i2 = e2 - gni1*un*sny(x,zp,yg); i3 = e3 - gni1*un*snz(x,zp,yg)
                         e1 = e1 - gn1*un*snx(x,zp,yg); e2 = e2 - gn1*un*sny(x,zp,yg); e3 = e3 - gn1*un*snz(x,zp,yg)
                         un = ffa(1)*snx(x,zp,yg) + ffa(2)*sny(x,zp,yg) + ffa(3)*snz(x,zp,yg)
                         ffa(1) = ffa(1) - gn1*un*snx(x,zp,yg); ffa(2) = ffa(2) - gn1*un*sny(x,zp,yg); ffa(3) = ffa(3) - gn1*un*snz(x,zp,yg)
                      end if
                      ! feed-forward: cancels the viscous diffusion of the target, which the
                      ! feedback alone follows only with an error of (nu k^2/gain)
                      rom(x,zp,j,1) = rom(x,zp,j,1) - ffv*ffa(1)
                      rom(x,zp,j,2) = rom(x,zp,j,2) - ffv*ffa(2)
                      rom(x,zp,j,3) = rom(x,zp,j,3) - ffv*ffa(3)
                      rint(x,zp,yg,1) = rint(x,zp,yg,1) + dtint*(i1 - rint(x,zp,yg,1)*rtaui)
                      rint(x,zp,yg,2) = rint(x,zp,yg,2) + dtint*(i2 - rint(x,zp,yg,2)*rtaui)
                      rint(x,zp,yg,3) = rint(x,zp,yg,3) + dtint*(i3 - rint(x,zp,yg,3)*rtaui)
                      rom(x,zp,j,1) = rom(x,zp,j,1) - e1*amp1 - rint(x,zp,yg,1)*rgh_ampl2
                      rom(x,zp,j,2) = rom(x,zp,j,2) - e2*amp1 - rint(x,zp,yg,2)*rgh_ampl2
                      rom(x,zp,j,3) = rom(x,zp,j,3) - e3*amp1 - rint(x,zp,yg,3)*rgh_ampl2
                   end if
                end do
             end do
          end do
          if (lfast) then
             ! the points of the forcing layer (list, see ibm_list): target
             !   uex = a1 c1 + a2 c2 + a3 (c2.n) n   (continuation of the fluid velocity)
             !   uin = b1 c1 + b2 c2 + b3 (c2.n) n   (its integral along the normal)
             !   t   = W uex + W' (uin - (uin.n) n) + ((uin - (uin.n) n).G) n
             ! with c1 = 2 f1 - f2/2, c2 = f2/2 - f1 from the probe values f1, f2 of each component,
             ! and the viscous force of the target for the feed-forward (ffa, ffb with d, e)
             amp1r = real(amp1,rp); amp2r = real(rgh_ampl2,rp); ffvr = real(ffv,rp)
             gn1r = real(gn1,rp); gni1r = real(gni1,rp)
             !$acc parallel loop present(ru, rom, rint, lpt, lsi, lsw, lco) &
             !$acc   private(x,zp,yg,k,g1,g2,c1r,c2r,cn,uxr,uir,far,fbr,r1,r2n,r3,tr,er,eir,q)
             do i = 1, nact
                x = lpt(1,i); zp = lpt(2,i); yg = lpt(3,i)
                r1 = lco(18,i); r2n = lco(19,i); r3 = lco(20,i)
                !$acc loop seq
                do k = 1, 3
                   g1 = stencil_valr(nxp, nzp, ny, ru(1,1,1,k), lsi(1,i), lsi(5,i), lsi(9,i), lsw(1,i), lsw(5,i), lsw(9,i))
                   g2 = stencil_valr(nxp, nzp, ny, ru(1,1,1,k), lsi(10,i), lsi(14,i), lsi(18,i), lsw(13,i), lsw(17,i), lsw(21,i))
                   c1r(k) = 2*g1 - 0.5_rp*g2
                   c2r(k) = 0.5_rp*g2 - g1
                end do
                cn = c2r(1)*r1 + c2r(2)*r2n + c2r(3)*r3
                uxr(1) = lco(1,i)*c1r(1) + lco(2,i)*c2r(1) + lco(3,i)*cn*r1
                uxr(2) = lco(1,i)*c1r(2) + lco(2,i)*c2r(2) + lco(3,i)*cn*r2n
                uxr(3) = lco(1,i)*c1r(3) + lco(2,i)*c2r(3) + lco(3,i)*cn*r3
                uir(1) = lco(4,i)*c1r(1) + lco(5,i)*c2r(1) + lco(6,i)*cn*r1
                uir(2) = lco(4,i)*c1r(2) + lco(5,i)*c2r(2) + lco(6,i)*cn*r2n
                uir(3) = lco(4,i)*c1r(3) + lco(5,i)*c2r(3) + lco(6,i)*cn*r3
                far(1) = lco(7,i)*c1r(1) + lco(8,i)*c2r(1) + lco(9,i)*cn*r1
                far(2) = lco(7,i)*c1r(2) + lco(8,i)*c2r(2) + lco(9,i)*cn*r2n
                far(3) = lco(7,i)*c1r(3) + lco(8,i)*c2r(3) + lco(9,i)*cn*r3
                fbr(1) = lco(10,i)*c1r(1) + lco(11,i)*c2r(1) + lco(12,i)*cn*r1
                fbr(2) = lco(10,i)*c1r(2) + lco(11,i)*c2r(2) + lco(12,i)*cn*r2n
                fbr(3) = lco(10,i)*c1r(3) + lco(11,i)*c2r(3) + lco(12,i)*cn*r3
                if (rgh_ext == 2) then
                   ! mirror image: the normal part of the odd reflection is reversed
                   q = 2*(uxr(1)*r1 + uxr(2)*r2n + uxr(3)*r3)
                   uxr(1) = uxr(1) - q*r1; uxr(2) = uxr(2) - q*r2n; uxr(3) = uxr(3) - q*r3
                   q = 2*(uir(1)*r1 + uir(2)*r2n + uir(3)*r3)
                   uir(1) = uir(1) - q*r1; uir(2) = uir(2) - q*r2n; uir(3) = uir(3) - q*r3
                   q = 2*(far(1)*r1 + far(2)*r2n + far(3)*r3)
                   far(1) = far(1) - q*r1; far(2) = far(2) - q*r2n; far(3) = far(3) - q*r3
                   q = 2*(fbr(1)*r1 + fbr(2)*r2n + fbr(3)*r3)
                   fbr(1) = fbr(1) - q*r1; fbr(2) = fbr(2) - q*r2n; fbr(3) = fbr(3) - q*r3
                end if
                q = fbr(1)*r1 + fbr(2)*r2n + fbr(3)*r3
                far(1) = far(1) + fbr(1) - q*r1; far(2) = far(2) + fbr(2) - q*r2n; far(3) = far(3) + fbr(3) - q*r3
                q = uir(1)*r1 + uir(2)*r2n + uir(3)*r3
                uir(1) = uir(1) - q*r1; uir(2) = uir(2) - q*r2n; uir(3) = uir(3) - q*r3
                q = uir(1)*lco(15,i) + uir(2)*lco(16,i) + uir(3)*lco(17,i)
                tr(1) = lco(13,i)*uxr(1) + lco(14,i)*uir(1) + q*r1
                tr(2) = lco(13,i)*uxr(2) + lco(14,i)*uir(2) + q*r2n
                tr(3) = lco(13,i)*uxr(3) + lco(14,i)*uir(3) + q*r3
                er(1) = ru(x,zp,yg,1) - tr(1); er(2) = ru(x,zp,yg,2) - tr(2); er(3) = ru(x,zp,yg,3) - tr(3)
                ! wall-normal part of the error with its own gains; feed-forward without that part
                q = er(1)*r1 + er(2)*r2n + er(3)*r3
                eir(1) = er(1) - gni1r*q*r1; eir(2) = er(2) - gni1r*q*r2n; eir(3) = er(3) - gni1r*q*r3
                er(1) = er(1) - gn1r*q*r1; er(2) = er(2) - gn1r*q*r2n; er(3) = er(3) - gn1r*q*r3
                q = far(1)*r1 + far(2)*r2n + far(3)*r3
                far(1) = far(1) - gn1r*q*r1; far(2) = far(2) - gn1r*q*r2n; far(3) = far(3) - gn1r*q*r3
                !$acc loop seq
                do k = 1, 3
                   rint(x,zp,yg,k) = rint(x,zp,yg,k) + dtint*(eir(k) - rint(x,zp,yg,k)*rtaui)
                   rom(x,zp,yg,k) = rom(x,zp,yg,k) - ffvr*far(k) - er(k)*amp1r - real(rint(x,zp,yg,k),rp)*amp2r
                end do
             end do
          end if
       else if (rough) then
          lint = nrint > 1
          !$acc parallel loop collapse(3) present(ru, rom, rgh_h, rint, eta, ywall) &
          !$acc   private(yg,yc,idx,nhit,rep,k,sfac,dep,iup,tgt)
          do j = 1, nyl
             do zp = 1, nzp
                do x = 1, nxp
                   yg = y0 + j
                   yc = 1d0 + eta(yg)
                   nhit = 0
                   if (yg >= ny-1-rgh_maxyn .and. yc <= rgh_h(x,zp)) nhit = nhit + 1
                   if (upper_wall .and. yg <= rgh_maxyn .and. yc >= 2d0 - rgh_h(x,zp)) nhit = nhit + 1
                   if (nhit > 0) then
                      if (yg <= rgh_maxyn) then
                         idx = yg
                      else
                         idx = rgh_maxyn + 1 + yg - (ny-1-rgh_maxyn)
                      end if
                      ! depth below the surface and smoothing weight (mirror forcing)
                      sfac = 0d0; dep = 0d0; iup = 0
                      if (rough_mode == 1) then
                         if (yg >= ny-1-rgh_maxyn .and. yc <= rgh_h(x,zp)) then
                            dep = rgh_h(x,zp) - yc
                         else
                            dep = yc - (2d0 - rgh_h(x,zp)); iup = 1
                         end if
                         sfac = smooth_s(dep/rgh_delta, min(rgh_smooth,2))
                      end if
                      !$acc loop seq
                      do rep = 1, nhit
                         !$acc loop seq
                         do k = 1, 3
                            tgt = 0d0
                            if (sfac > 0d0) tgt = mirror_target(ldr, ny, ru(x,zp,1,k), ywall, rgh_h(x,zp)+dep, sfac, iup)
                            rom(x,zp,j,k) = rom(x,zp,j,k) - (ru(x,zp,j,k) - tgt)*amp1
                            if (lint) then
                               rint(x,zp,idx,k) = rint(x,zp,idx,k) + dtint*(ru(x,zp,j,k) - tgt)
                               rom(x,zp,j,k) = rom(x,zp,j,k) - rint(x,zp,idx,k)*rgh_ampl2
                            end if
                         end do
                      end do
                   end if
                end do
             end do
          end do
       end if

       ! parametric forcing of modelled roughness: -(A + B|u_i|) u_i on u and w
       if (pfa) then
          lmsk = rough .and. rough_mode == 2
          nhit = 1
          if (pfa_upper) nhit = 2
          !$acc parallel loop collapse(3) present(ru, rom, sdf, pfa_a, pfa_b, pfa_y0, pfa_w, ywall) &
          !$acc   private(yg, rep, dep, rr, k, c1, c2, vu1, vu3, ldir)
          do j = 1, nyl
             do zp = 1, nzp
                do x = 1, nxp
                   yg = y0 + j
                   ! solid block next to the roughness (smooth patch): linear damping of all components,
                   ! top edge spread over one grid interval
                   if (pfa_hs > 0d0 .and. pfa_w(x,zp) < 1d0) then
                      dep = min(ywall(yg), 2d0 - ywall(yg))
                      if (.not. pfa_upper) dep = ywall(yg)
                      rr = 0.5d0*abs(ywall(min(yg+1,ny)) - ywall(max(yg-1,1)))
                      rr = max(0d0, min(1d0, 0.5d0 + (pfa_hs - dep)/rr))
                      if (rr > 0d0) then
                         c1 = (1d0 - pfa_w(x,zp))*pfa_as*rr
                         rom(x,zp,j,1) = rom(x,zp,j,1) - real(c1,rp)*ru(x,zp,j,1)
                         rom(x,zp,j,2) = rom(x,zp,j,2) - real(c1,rp)*ru(x,zp,j,2)
                         rom(x,zp,j,3) = rom(x,zp,j,3) - real(c1,rp)*ru(x,zp,j,3)
                      end if
                   end if
                   ldir = pfa_w(x,zp) > 0d0
                   if (ldir .and. lmsk) ldir = sdf(x,zp,yg) > 0d0
                   if (ldir) then
                      !$acc loop seq
                      do rep = 1, nhit
                         if (rep == 1) then
                            dep = ywall(yg) - pfa_y0(x,zp)
                         else
                            dep = 2d0 - ywall(yg) - pfa_y0(x,zp)
                         end if
                         if (dep >= 0d0 .and. dep < pfa_dmax) then
                            rr = dep*pfa_rdt
                            k = min(int(rr) + 1, pfa_nt - 1)
                            rr = rr - real(k-1,dp)
                            c1 = pfa_w(x,zp)*((1d0 - rr)*pfa_a(k) + rr*pfa_a(k+1))
                            c2 = pfa_w(x,zp)*((1d0 - rr)*pfa_b(k) + rr*pfa_b(k+1))
                            vu1 = ru(x,zp,j,1); vu3 = ru(x,zp,j,3)
                            rom(x,zp,j,1) = rom(x,zp,j,1) - (real(c1,rp) + real(c2,rp)*abs(vu1))*vu1
                            rom(x,zp,j,3) = rom(x,zp,j,3) - (real(c1,rp) + real(c2,rp)*abs(vu3))*vu3
                            if (pfa_v) then
                               vu1 = ru(x,zp,j,2)
                               if (pfa_vmag) then
                                  ! quadratic part with the velocity magnitude (|v| alone is small near the crests)
                                  vu3 = sqrt(ru(x,zp,j,1)**2 + vu1**2 + ru(x,zp,j,3)**2)
                                  rom(x,zp,j,2) = rom(x,zp,j,2) - real(pfa_fv,rp)*(real(c1,rp) + real(c2,rp)*vu3)*vu1
                               else
                                  rom(x,zp,j,2) = rom(x,zp,j,2) - real(pfa_fv,rp)*(real(c1,rp) + real(c2,rp)*abs(vu1))*vu1
                               end if
                            end if
                         end if
                      end do
                   end if
                end do
             end do
          end do
       end if

       ! scalars: H_theta = -(u dth/dx + v dth/dy + w dth/dz) + source_u*u
       call ptoc(5)
       do is = 1, nsc
          ! conjugate heat transfer: scalars 2m-1 (fluid) and 2m (solid) form pair m
          lcht = is <= 2*ncht
          lfl = lcht .and. mod(is,2) == 1
          lso = lcht .and. mod(is,2) == 0
          ip = (is + 1)/2
          if (lfl) then
             ! both temperature fields of the pair in physical space (all planes:
             ! rough_mode 2 runs with nyb = ny), before th(.,is) is overwritten
             call fill_cb(th(1,1,1,is), y0, nyl, 0)
             call fft_b2d(cb, rcht(1,1,1,1))
             call fill_cb(th(1,1,1,is+1), y0, nyl, 0)
             call fft_b2d(cb, rcht(1,1,1,2))
          end if
          if (lcht) then
             ck = cht_k(ip); cc = cht_c(ip); cq = cht_qs(ip)
          end if
          if (lcht) then
             ! the field itself is in rcht already (only the statistics take it from rth)
             if (do_stat) then
                !$acc parallel loop collapse(3) present(rth, rcht)
                do j = 1, nyl
                   do zp = 1, nzp
                      do x = 1, nxp
                         rth(x,zp,j,1) = rcht(x,zp,y0+j,2-mod(is,2))
                      end do
                   end do
                end do
             end if
          else
             call fill_cb(th(1,1,1,is), y0, nyl, 0)
             call fft_b2d(cb, rth(1,1,1,1))
          end if
          if (.not. lso) then
             ! gradient (the solid field of a pair is not advected)
             call fill_cb(th(1,1,1,is), y0, nyl, 1)
             call fft_b2d(cb, rth(1,1,1,2))
             call fill_cb(dth(1,1,1,is), y0, nyl, 0)
             call fft_b2d(cb, rth(1,1,1,3))
             call fill_cb(th(1,1,1,is), y0, nyl, 2)
             call fft_b2d(cb, rth(1,1,1,4))
          end if
          if (do_stat) then
             ks = 9 + 5*(is-1)
             ! stat_mask: fluid points only; the solid field of a conjugate pair: solid points only
             lmsk = stat_mask .and. rough .and. rough_mode == 2
             !$acc parallel loop gang present(ru, rth, stat, sdf) private(t1,t2,t3,t4,t5)
             do j = 1, nyl
                t1 = 0; t2 = 0; t3 = 0; t4 = 0; t5 = 0
                !$acc loop vector collapse(2) reduction(+:t1,t2,t3,t4,t5)
                do zp = 1, nzp
                   do x = 1, nxp
                      tt = rth(x,zp,j,1)
                      if (lmsk) then
                         if ((sdf(x,zp,y0+j) <= 0d0) .neqv. lso) tt = 0d0
                      end if
                      t1 = t1 + tt; t2 = t2 + tt*tt
                      t3 = t3 + ru(x,zp,j,1)*tt; t4 = t4 + ru(x,zp,j,2)*tt
                      t5 = t5 + ru(x,zp,j,3)*tt
                   end do
                end do
                stat(y0+j,ks+1) = stat(y0+j,ks+1) + t1*rnorm
                stat(y0+j,ks+2) = stat(y0+j,ks+2) + t2*rnorm
                stat(y0+j,ks+3) = stat(y0+j,ks+3) + t3*rnorm
                stat(y0+j,ks+4) = stat(y0+j,ks+4) + t4*rnorm
                stat(y0+j,ks+5) = stat(y0+j,ks+5) + t5*rnorm
             end do
          end if
          src = source_u(is); srcc = source_c(is)
          if (lso) then
             ! solid temperature: conduction and the heat source cht_qs.  Inside
             ! the fluid the field is only a continuation; with cht_xsrc it gets
             ! there the source prepared with the fluid field (rth(.,5), below).
             !$acc parallel loop collapse(3) present(rth, sdf)
             do j = 1, nyl
                do zp = 1, nzp
                   do x = 1, nxp
                      if (cht_xsrc .and. sdf(x,zp,y0+j) > 0d0) then
                         rth(x,zp,j,4) = rth(x,zp,j,5)
                      else
                         rth(x,zp,j,4) = cq
                      end if
                   end do
                end do
             end do
          else if (lfl) then
             ! Fluid temperature, and the sources of both continuations (cht_xsrc).
             ! The continuation of the flux-side field o into the other material is
             ! T_c = T_w + (k_t/k_o)(T_t - T_w), T_t the temperature-side field.
             ! It obeys the equation of field o, dT_c/dt = alpha_o lap(T_c) + S, if
             !   S = (k_t/k_o) (N_t + (alpha_t - alpha_o) lap(T_t)),
             ! N_t = advection and sources of field t.  In the steady state this is
             ! N_t (rho c)_t/(rho c)_o (same heat flux in the continuation, which
             ! then has no kink where the layer forcing ends); for fluctuations it
             ! keeps the time scale of field t.  The continuation of the
             ! temperature-side field (odd reflection) gets the source of the other
             ! field times the heat capacity ratio.  lth holds lap(T_t).
             ck = cht_k(ip); cc = cht_c(ip); cq = cht_qs(ip)
             xg = 1d0/cc; xgl = 0d0                     ! solid field in the fluid: xg*N_f + xgl*lap(T_f)
             fg0 = cc*cq; fgl = 0d0                     ! fluid field in the solid: fg0 + fgl*lap(T_s)
             if (cht_neu == 1) then
                if (ck >= 1d0) then
                   xg = 1d0/ck; xgl = (1d0/ck - 1d0/cc)/(re*pr(is))
                else
                   fg0 = ck*cq; fgl = (ck - cc)/(re*pr(is+1))
                end if
                call fill_cb(lth(1,1,1,ip), y0, nyl, 0)
                call fft_b2d(cb, rth(1,1,1,5))
             end if
             !$acc parallel loop collapse(3) present(ru, rth, sdf) private(t1, t2)
             do j = 1, nyl
                do zp = 1, nzp
                   do x = 1, nxp
                      t1 = 0d0; if (cht_neu == 1) t1 = rth(x,zp,j,5)
                      t2 = -(ru(x,zp,j,1)*rth(x,zp,j,2) + ru(x,zp,j,2)*rth(x,zp,j,3) &
                           + ru(x,zp,j,3)*rth(x,zp,j,4)) + src*ru(x,zp,j,1) + srcc
                      rth(x,zp,j,5) = xg*t2 + xgl*t1
                      if (cht_xsrc .and. sdf(x,zp,y0+j) <= 0d0) then
                         rth(x,zp,j,4) = fg0 + fgl*t1
                      else
                         rth(x,zp,j,4) = t2
                      end if
                   end do
                end do
             end do
          else
             !$acc parallel loop collapse(3) present(ru, rth, sdf)
             do j = 1, nyl
                do zp = 1, nzp
                   do x = 1, nxp
                      rth(x,zp,j,4) = -(ru(x,zp,j,1)*rth(x,zp,j,2) + ru(x,zp,j,2)*rth(x,zp,j,3) &
                                      + ru(x,zp,j,3)*rth(x,zp,j,4)) + src*ru(x,zp,j,1) + srcc
                      if (lnad) then
                         if (sdf(x,zp,y0+j) <= 0d0) rth(x,zp,j,4) = 0
                      end if
                   end do
                end do
             end do
          end if
          call ptoc(6)
          if (lcht) then
             ! Conjugate heat transfer, one temperature field per material (odd
             ! scalar of the pair: fluid, even: solid).  Each field is continued
             ! into the other material and forced there to a target inside the
             ! layer of thickness cht_delta behind the surface (full gain up to
             ! half the thickness, fading to zero at the edge; free beyond).
             ! The field of the less conducting material takes the surface
             ! temperature of the other one: target = odd reflection about T_w,
             ! 2 T_other(foot) - T_own(mirror point).  The field of the better
             ! conductor takes the heat flux: target = T_own(foot) +
             ! (k_other/k_own) (T_other(x) - T_other(foot)), i.e. its own surface
             ! value and the normal gradient of the other field times the
             ! conductivity ratio, without extrapolation (cht_neu = 1).  With
             ! this assignment the flux ratio is always <= 1, which keeps the
             ! explicit coupling stable for any k_s/k_f.
             ! cht_neu = 0 is the first version of the flux side: cubic through
             ! the own values at h, 2h, 3h behind the surface with the surface
             ! gradient of the other field (one-sided, third order, h = layer/3).
             own = 1; if (lso) own = 2
             oth = 3 - own
             sg = 1d0; if (lfl) sg = -1d0              ! outward direction = sg*grad(phi)
             ldir = lfl .eqv. (ck >= 1d0)
             rk = ck; if (lso) rk = 1d0/ck             ! k_other/k_own
             ! Integral part (leaky).  Solid field: reduced for a slowly diffusing solid (a solid field
             ! that diffuses faster than the fluid field, k_s/k_f > C_s/C_f, is not held by the
             ! proportional force alone; on a slow one the integral part makes the transient worse).
             ! Fluid field: only where it takes the temperature (k_s >= k_f); without it the surface
             ! values of the two fields differ by a few per cent of the surface temperature at k_s/k_f = 100.
             gic = 0d0
             if (lso) gic = gi0*min(1d0, ck/cc)
             if (lfl .and. ldir .and. cht_neu == 1) gic = gi0
             !$acc parallel loop collapse(3) present(rth, rcht, sdf, snx, sny, snz, rint, ywall, ydi, dlc) &
             !$acc   private(yg,dep,etal,wgt,tgt,xq,yq,zq,tw,tm,t1,t2,t3,e1,dnx,dny,dnz, &
             !$acc           xf,yf,zf,hx,hy,hz,gh,f1,f2,f3,c2,c3,rr,dl,hp,si,sk,sj,swx,swy,swz)
             do j = 1, nyl
                do zp = 1, nzp
                   do x = 1, nxp
                      yg = y0 + j
                      dep = sg*sdf(x,zp,yg)
                      ! layer thickness: a length, or cells along the normal at the foot point
                      dl = dlc(x,zp,yg)
                      hp = dl/3d0
                      if (dep < dl .and. (dep > 0d0 .or. (lfl .and. dep >= 0d0))) then
                         etal = dep/dl
                         wgt = 1d0
                         if (etal > 0.5d0) wgt = 0.5d0*(1d0 - cos(2d0*pi*etal))
                         xq = real(x-1,dp)*dxp; yq = ywall(yg); zq = real(zp-1,dp)*dzp
                         dnx = sg*dep*snx(x,zp,yg); dny = sg*dep*sny(x,zp,yg); dnz = sg*dep*snz(x,zp,yg)
                         if (ldir) then
                            ! odd reflection about the surface temperature of the other field
                            tw = interp3(nxp, nzp, ny, rcht(1,1,1,oth), ywall, ydi, xq - dnx, yq - dny, zq - dnz, rdxp, rdzp)
                            tm = interp3(nxp, nzp, ny, rcht(1,1,1,own), ywall, ydi, xq - 2d0*dnx, yq - 2d0*dny, zq - 2d0*dnz, rdxp, rdzp)
                            tgt = 2d0*tw - tm
                         else if (cht_neu == 1) then
                            ! own surface value + (k_other/k_own)*(other field - its surface value): the same
                            ! surface temperature and the right normal gradient, no extrapolation
                            xf = xq - dnx; yf = yq - dny; zf = zq - dnz
                            call stencil3(nxp, nzp, ny, ywall, ydi, xf, yf, zf, rdxp, rdzp, 0, 0, 0, &
                                          si(1,1), sk(1,1), sj(1), swx(1,1), swy(1,1), swz(1,1))
                            tw = stencil_val(nxp, nzp, ny, rcht(1,1,1,oth), si(1,1), sk(1,1), sj(1), swx(1,1), swy(1,1), swz(1,1))
                            f1 = stencil_val(nxp, nzp, ny, rcht(1,1,1,own), si(1,1), sk(1,1), sj(1), swx(1,1), swy(1,1), swz(1,1))
                            tgt = f1 + rk*(rcht(x,zp,yg,oth) - tw)
                         else
                            ! probes on the normal through the foot point (xf,yf,zf), spacing hp
                            xf = xq - dnx; yf = yq - dny; zf = zq - dnz
                            hx = sg*hp*snx(x,zp,yg); hy = sg*hp*sny(x,zp,yg); hz = sg*hp*snz(x,zp,yg)
                            ! gradient of the other field at the surface (third order, one-sided), times hp k_other/k_own
                            tw = interp3(nxp, nzp, ny, rcht(1,1,1,oth), ywall, ydi, xf, yf, zf, rdxp, rdzp)
                            t1 = interp3(nxp, nzp, ny, rcht(1,1,1,oth), ywall, ydi, xf + hx, yf + hy, zf + hz, rdxp, rdzp)
                            t2 = interp3(nxp, nzp, ny, rcht(1,1,1,oth), ywall, ydi, xf + 2d0*hx, yf + 2d0*hy, zf + 2d0*hz, rdxp, rdzp)
                            t3 = interp3(nxp, nzp, ny, rcht(1,1,1,oth), ywall, ydi, xf + 3d0*hx, yf + 3d0*hy, zf + 3d0*hz, rdxp, rdzp)
                            gh = rk*(-11d0*tw + 18d0*t1 - 9d0*t2 + 2d0*t3)/6d0
                            ! cubic through the own values at -hp, -2hp, -3hp with the slope gh/hp at the surface
                            f1 = interp3(nxp, nzp, ny, rcht(1,1,1,own), ywall, ydi, xf - hx, yf - hy, zf - hz, rdxp, rdzp)
                            f2 = interp3(nxp, nzp, ny, rcht(1,1,1,own), ywall, ydi, xf - 2d0*hx, yf - 2d0*hy, zf - 2d0*hz, rdxp, rdzp)
                            f3 = interp3(nxp, nzp, ny, rcht(1,1,1,own), ywall, ydi, xf - 3d0*hx, yf - 3d0*hy, zf - 3d0*hz, rdxp, rdzp)
                            c3 = (-2.5d0*f1 + 4d0*f2 - 1.5d0*f3 + gh)/11d0
                            c2 = 0.5d0*(f3 - 2d0*f2 + f1) + 6d0*c3
                            rr = dep/hp
                            tgt = f1 + gh - c2 + c3 + rr*(gh + rr*(c2 + rr*c3))
                         end if
                         e1 = rcht(x,zp,yg,own) - tgt
                         rint(x,zp,yg,3+is) = rint(x,zp,yg,3+is) + dtint*(e1 - rint(x,zp,yg,3+is)*rtaui)
                         rth(x,zp,j,4) = rth(x,zp,j,4) - wgt*(e1*ampc + rint(x,zp,yg,3+is)*gic)
                      end if
                   end do
                end do
             end do
          else if (rough .and. rough_mode == 2) then
             !$acc parallel loop collapse(3) present(rth, sdf, snx, sny, snz, rint, ywall, ydi, dlr) &
             !$acc   private(yg,sfac,dep,tgt,xq,yq,zq,dl)
             do j = 1, nyl
                do zp = 1, nzp
                   do x = 1, nxp
                      yg = y0 + j
                      if (sdf(x,zp,yg) <= 0d0) then
                         dep = -sdf(x,zp,yg)
                         dl = dlr(x,zp,yg)
                         sfac = smooth_s(dep/dl, min(rgh_smooth,2))
                         xq = real(x-1,dp)*dxp + 2d0*dep*snx(x,zp,yg)
                         yq = ywall(yg)        + 2d0*dep*sny(x,zp,yg)
                         zq = real(zp-1,dp)*dzp + 2d0*dep*snz(x,zp,yg)
                         tgt = 0d0
                         if (sfac > 0d0) tgt = -sfac*interp3(nxp, nzp, ny, rth(1,1,1,1), ywall, ydi, xq, yq, zq, rdxp, rdzp)
                         rint(x,zp,yg,3+is) = rint(x,zp,yg,3+is) + dtint*(rth(x,zp,j,1) - tgt - rint(x,zp,yg,3+is)*rtaui)
                         rth(x,zp,j,4) = rth(x,zp,j,4) - (rth(x,zp,j,1) - tgt)*amp1 - rint(x,zp,yg,3+is)*rgh_ampl2
                      end if
                   end do
                end do
             end do
          else if (rough) then
             !$acc parallel loop collapse(3) present(rth, rgh_h, rint, eta, ywall) &
             !$acc   private(yg,yc,idx,nhit,rep,sfac,dep,iup,tgt)
             do j = 1, nyl
                do zp = 1, nzp
                   do x = 1, nxp
                      yg = y0 + j
                      yc = 1d0 + eta(yg)
                      nhit = 0
                      if (yg >= ny-1-rgh_maxyn .and. yc <= rgh_h(x,zp)) nhit = nhit + 1
                      if (upper_wall .and. yg <= rgh_maxyn .and. yc >= 2d0 - rgh_h(x,zp)) nhit = nhit + 1
                      if (nhit > 0) then
                         if (yg <= rgh_maxyn) then
                            idx = yg
                         else
                            idx = rgh_maxyn + 1 + yg - (ny-1-rgh_maxyn)
                         end if
                         sfac = 0d0; dep = 0d0; iup = 0
                         if (rough_mode == 1) then
                            if (yg >= ny-1-rgh_maxyn .and. yc <= rgh_h(x,zp)) then
                               dep = rgh_h(x,zp) - yc
                            else
                               dep = yc - (2d0 - rgh_h(x,zp)); iup = 1
                            end if
                            sfac = smooth_s(dep/rgh_delta, min(rgh_smooth,2))
                         end if
                         !$acc loop seq
                         do rep = 1, nhit
                            tgt = 0d0
                            if (sfac > 0d0) tgt = mirror_target(ldr, ny, rth(x,zp,1,1), ywall, rgh_h(x,zp)+dep, sfac, iup)
                            rint(x,zp,idx,3+is) = rint(x,zp,idx,3+is) + dtint*(rth(x,zp,j,1) - tgt)
                            rth(x,zp,j,4) = rth(x,zp,j,4) - (rth(x,zp,j,1) - tgt)*amp1 - rint(x,zp,idx,3+is)*rgh_ampl2
                         end do
                      end if
                   end do
                end do
             end do
          end if
          call ptoc(7)
          call fft_f2d(rth(1,1,1,4), cb)
          call store_cb(th(1,1,1,is), y0, nyl)
       end do

       ! back to Fourier space, truncate, store in place of the velocities
       call ptoc(4)
       do i = 1, 3
          call fft_f2d(rom(1,1,1,i), cb)
          call store_cb(u(1,1,1,i), y0, nyl)
       end do
    end do

    if (do_cfl) cflp = cmax
  end subroutine nonlin

  !=====================================================================
  ! Partial right-hand sides for the first (Euler/RK) substep and the
  ! vorticities omx, omz (prhs.f).  an = dt*a_1
  !=====================================================================
  subroutine prhs_init(an)
    real(dp), intent(in) :: an
    integer :: z0, nzl, x, z, zg, j, is, ld, ip, isl
    real(dp) :: a, b, k2, lam, lam3
    complex(dp) :: ia, ib
    complex(dp) :: tu(ny), tw(ny)

    ld = nkx*nzb
    call ptic()
    do z0 = 0, nz-1, nzb
       nzl = min(nzb, nz-z0)
       call dct_fwd(nzl, z0, u(1,1,1,1), h1, 1d0, .false.)
       call dct_fwd(nzl, z0, u(1,1,1,2), h2, 1d0, .false.)
       call dct_fwd(nzl, z0, u(1,1,1,3), h3, 1d0, .false.)
       do is = 1, nsc
          call dct_fwd(nzl, z0, th(1,1,1,is), thc(1,1,1,is), 1d0, .false.)
       end do
       if (z0 == 0) then
          !$acc parallel loop present(hm, h1, h3, thc)
          do j = 1, ny
             hm(j,1) = h1(1,1,j)
             hm(j,2) = h3(1,1,j)
             !$acc loop seq
             do is = 1, nsc
                hm(j,2+is) = thc(1,1,j,is)
             end do
          end do
          !$acc update host(hm)
       end if

       !$acc parallel loop collapse(2) default(present) private(zg,a,b,k2,lam,lam3,ia,ib,isl)
       do z = 1, nzl
          do x = 1, nkx
             zg = z0 + z
             if (zg == nz/2+1) then
                !$acc loop seq
                do j = 1, ny
                   ox(x,z,j) = 0d0; oz(x,z,j) = 0d0
                   pv(x,zg,j) = 0d0; pomy(x,zg,j) = 0d0
                end do
                !$acc loop seq
                do is = 1, nsc
                   !$acc loop seq
                   do j = 1, ny
                      dthc(x,z,j,is) = 0d0; pth(x,zg,j,is) = 0d0
                   end do
                end do
                !$acc loop seq
                do ip = 1, ncht
                   !$acc loop seq
                   do j = 1, ny
                      lthc(x,z,j,ip) = 0d0
                   end do
                end do
             else
                a = alfa(x); b = beta(zg)
                k2 = a*a + b*b
                lam = k2 - 2d0*re/an
                ia = iu*a; ib = iu*b
                ! omy
                !$acc loop seq
                do j = 1, ny
                   omy(x,z,j) = ib*h1(x,z,j) - ia*h3(x,z,j)
                end do
                ! omx = dw/dy - i*beta*v ; omz = -du/dy + i*alfa*v
                call dcheb_c(ny, ld, h3(x,z,1), ox(x,z,1))
                call dcheb_c(ny, ld, h1(x,z,1), oz(x,z,1))
                !$acc loop seq
                do j = 1, ny
                   ox(x,z,j) =  ox(x,z,j) - ib*h2(x,z,j)
                   oz(x,z,j) = -oz(x,z,j) + ia*h2(x,z,j)
                end do
                ! phi = (D2-k2) v
                call dcheb_c(ny, ld, h2(x,z,1), w1(x,z,1))
                call dcheb_c(ny, ld, w1(x,z,1), ph(x,z,1))
                !$acc loop seq
                do j = 1, ny
                   ph(x,z,j) = ph(x,z,j) - k2*h2(x,z,j)
                end do
                ! pomy = -D2 omy + lam*omy
                call dcheb_c(ny, ld, omy(x,z,1), w1(x,z,1))
                call dcheb_c(ny, ld, w1(x,z,1), w2(x,z,1))
                !$acc loop seq
                do j = 1, ny
                   pomy(x,zg,j) = -w2(x,z,j) + lam*omy(x,z,j)
                end do
                ! pv = -D2 phi + lam*phi
                call dcheb_c(ny, ld, ph(x,z,1), w1(x,z,1))
                call dcheb_c(ny, ld, w1(x,z,1), w2(x,z,1))
                !$acc loop seq
                do j = 1, ny
                   pv(x,zg,j) = -w2(x,z,j) + lam*ph(x,z,j)
                end do
                ! scalars
                !$acc loop seq
                do is = 1, nsc
                   lam3 = k2 - 2d0*pr(is)*re/an
                   call dcheb_c(ny, ld, thc(x,z,1,is), dthc(x,z,1,is))
                   call dcheb_c(ny, ld, dthc(x,z,1,is), w1(x,z,1))
                   !$acc loop seq
                   do j = 1, ny
                      pth(x,zg,j,is) = -w1(x,z,j) + lam3*thc(x,z,j,is)
                   end do
                end do
                ! conjugate heat transfer: Laplacian of the temperature-side field of each pair
                !$acc loop seq
                do ip = 1, ncht
                   isl = lsrc(ip)
                   call dcheb_c(ny, ld, dthc(x,z,1,isl), w1(x,z,1))
                   !$acc loop seq
                   do j = 1, ny
                      lthc(x,z,j,ip) = w1(x,z,j) - k2*thc(x,z,j,isl)
                   end do
                end do
             end if
          end do
       end do

       call ptoc(10)
       call dct_bwd(nzl, z0, ox, omx(1,1,1), .false.)
       call dct_bwd(nzl, z0, oz, omz(1,1,1), .false.)
       do is = 1, nsc
          call dct_bwd(nzl, z0, dthc(1,1,1,is), dth(1,1,1,is), .false.)
       end do
       do ip = 1, ncht
          call dct_bwd(nzl, z0, lthc(1,1,1,ip), lth(1,1,1,ip), .false.)
       end do
    end do

    ! wavenumber zero (host)
    call dcheb_c(ny, 1, hm(1,1), tu); call dcheb_c(ny, 1, tu, tw)
    puw(:,1) = -2d0*re/an*real(hm(:,1),dp) - real(tw,dp)
    call dcheb_c(ny, 1, hm(1,2), tu); call dcheb_c(ny, 1, tu, tw)
    puw(:,2) = -2d0*re/an*real(hm(:,2),dp) - real(tw,dp)
    do is = 1, nsc
       call dcheb_c(ny, 1, hm(1,2+is), tu); call dcheb_c(ny, 1, tu, tw)
       puw(:,2+is) = -2d0*pr(is)*re/an*real(hm(:,2+is),dp) - real(tw,dp)
    end do
  end subroutine prhs_init

  !=====================================================================
  ! Mass flux of a mean profile given by its Chebyshev coefficients
  ! (as in linearbl.f)
  !=====================================================================
  function mass_flux(a) result(mf)
    complex(dp), intent(in) :: a(ny)
    real(dp) :: mf
    integer :: y
    mf = 0d0
    do y = 1, ny, 2
       mf = mf - real(a(y),dp)*2d0/real((y-1)**2-1,dp)
    end do
    mf = mf - (u0low+u0upp)
  end function mass_flux

  !=====================================================================
  ! Wavenumber zero: mean profiles u0, w0, theta0 (host, linearbl.f)
  !   in : hm(:,1)=H1, hm(:,2)=H3, hm(:,2+is)=H_theta (Chebyshev coeff.)
  !   out: um(:,1)=u0, um(:,2)=w0, um(:,3)=du0/dy, um(:,4)=dw0/dy,
  !        um(:,4+2is-1)=theta0, um(:,4+2is)=dtheta0/dy
  !=====================================================================
  subroutine mean_step(an, bn, anp1, bnp1)
    real(dp), intent(in) :: an, bn, anp1, bnp1
    complex(dp), dimension(ny) :: fu, fw, uw1, uw2, uw3, d1, d2, d3, tmp, fth, tht, dtht
    real(dp) :: cmh(ny), dih(ny), drh(ny)
    real(dp) :: c1, c2, c3, c4, lam, lam3, mflux1, mflux2, fact, duw1, duw2, duw3
    real(dp) :: b1, b2, g1, g2, rr
    complex(dp) :: cint, cs, cs2, cw1, cw2, cp1, cp2
    real(dp) :: huw(ny,2+max(nsc,1))
    integer :: is, y

    c1 = 2d0*re/(an+bn)*an
    do y = 1, ny
       huw(y,1) = real(hm(y,1),dp)
       huw(y,2) = real(hm(y,2),dp)
       fu(y) = puw(y,1) - c1*huw(y,1)
       fw(y) = puw(y,2) - c1*huw(y,2)
    end do
    fu(1) = fu(1) + 2d0*re*px

    lam = 2d0*re/(an+bn)
    call tau_factor(ny, 1, lam, cmh, dih, drh)
    b1 = 0.5d0*(u0upp+u0low); b2 = 0.5d0*(u0upp-u0low)
    call tau_solve(ny, 1, lam, cmh, dih, drh, b1, b2, 0, fu, uw1)
    if (cflux) then
       ! correct the pressure gradient to keep the mass flux (linearbl.f)
       mflux1 = mass_flux(uw1)
       fu(1) = fu(1) + 2d0*re*px
       call tau_solve(ny, 1, lam, cmh, dih, drh, b1, b2, 0, fu, uw1)
       mflux2 = mass_flux(uw1)
       fu(1) = fu(1) - 4d0*re*px
       px = px*(1d0 + (mflux-mflux1)/(mflux2-mflux1))
       fu(1) = fu(1) + 2d0*re*px
       call tau_solve(ny, 1, lam, cmh, dih, drh, b1, b2, 0, fu, uw1)
    end if
    b1 = 0.5d0*(w0upp+w0low); b2 = 0.5d0*(w0upp-w0low)
    call tau_solve(ny, 1, lam, cmh, dih, drh, b1, b2, 0, fw, uw2)
    if (slip_len > 0d0) then
       ! u -+ slip_len du/dy = 0 at y = +-1: add the even (uw3) and odd (tmp) homogeneous solutions
       call tau_solve(ny, 1, lam, cmh, dih, drh, 1d0, 0d0, 1, fu, uw3)
       call tau_solve(ny, 1, lam, cmh, dih, drh, 0d0, 1d0, 1, fu, tmp)
       call cheb_d_at_pm1(ny, 1, uw3, cs, cs2); g1 = real(cs,dp)
       call cheb_d_at_pm1(ny, 1, tmp, cs, cs2); g2 = real(cs,dp)
       call cheb_d_at_pm1(ny, 1, uw1, cs, cs2)
       uw1 = uw1 + slip_len*(cs2 - cs)/(2d0*(1d0 + slip_len*g1))*uw3 - slip_len*(cs + cs2)/(2d0*(1d0 + slip_len*g2))*tmp
       call cheb_d_at_pm1(ny, 1, uw2, cs, cs2)
       uw2 = uw2 + slip_len*(cs2 - cs)/(2d0*(1d0 + slip_len*g1))*uw3 - slip_len*(cs + cs2)/(2d0*(1d0 + slip_len*g2))*tmp
    end if
    call dcheb_c(ny, 1, uw1, d1)
    call dcheb_c(ny, 1, uw2, d2)

    if (ibc /= 0) then
       ! prescribed du/dy, dw/dy at the upper boundary (free slip: 0)
       call tau_solve(ny, 1, lam, cmh, dih, drh, 1d0, 1d0, 1, fu, uw3)
       call dcheb_c(ny, 1, uw3, d3)
       call cheb_at_p1(ny, 1, d1, cs); duw1 = real(cs,dp)
       call cheb_at_p1(ny, 1, d2, cs); duw2 = real(cs,dp)
       call cheb_at_p1(ny, 1, d3, cs); duw3 = real(cs,dp)
       cint = uw1(1) - ((duw1-du0upp)/duw3)*uw3(1)
       d1 = d1 - ((duw1-du0upp)/duw3)*d3
       call icheb_c(ny, 1, d1, cint, uw1)
       cint = uw2(1) - (duw2/duw3)*uw3(1)
       d2 = d2 - (duw2/duw3)*d3
       call icheb_c(ny, 1, d2, cint, uw2)
    end if

    um(:,1) = uw1; um(:,2) = uw2; um(:,3) = d1; um(:,4) = d2

    ! partial right-hand sides for the next substep
    c1 = 2d0*re/(anp1+bnp1)
    c2 = 2d0*re*bnp1/(anp1+bnp1)
    call dcheb_c(ny, 1, uw1, tmp); call dcheb_c(ny, 1, tmp, fu)
    call dcheb_c(ny, 1, uw2, tmp); call dcheb_c(ny, 1, tmp, fw)
    do y = 1, ny
       puw(y,1) = -real(fu(y),dp) - c1*real(uw1(y),dp) - c2*huw(y,1)
       puw(y,2) = -real(fw(y),dp) - c1*real(uw2(y),dp) - c2*huw(y,2)
    end do

    ! scalars (given values at the walls, or zero flux with tbc)
    do is = 1, nsc
       fact = 2d0*pr(is)*re*an/(an+bn)
       do y = 1, ny
          huw(y,2+is) = real(hm(y,2+is),dp)
          fth(y) = puw(y,2+is) - fact*huw(y,2+is)
       end do
       lam3 = 2d0*pr(is)*re/(an+bn)
       call tau_factor(ny, 1, lam3, cmh, dih, drh)
       b1 = 0.5d0*(theta_upp(is)+theta_low(is)); b2 = 0.5d0*(theta_upp(is)-theta_low(is))
       call tau_solve(ny, 1, lam3, cmh, dih, drh, b1, b2, 0, fth, tht)
       if (tbc(is) /= 0) then
          ! zero-flux wall(s): add the homogeneous solutions
          call tau_solve(ny, 1, lam3, cmh, dih, drh, 1d0, 0d0, 1, fth, tmp)
          call tau_solve(ny, 1, lam3, cmh, dih, drh, 0d0, 1d0, 1, fth, dtht)
          call cheb_d_at_pm1(ny, 1, tmp, cs, cs2);  g1 = real(cs,dp)
          call cheb_d_at_pm1(ny, 1, dtht, cs, cs2); g2 = real(cs,dp)
          call cheb_d_at_pm1(ny, 1, tht, cs, cs2)
          if (tfx(is) > 0d0) then              ! wall gradient = tfx * the one of the fluid field of the pair
             cs = cs - tfx(is)*cp1; cs2 = cs2 - tfx(is)*cp2
          end if
          if (tbc(is) == 4) then
             ! slab behind the walls: one-dimensional conduction to its outer surface (temperature slab_t),
             ! with the heat source of the solid for a solid temperature field
             rr = slab_t(is)/slab_l(is)
             if (is <= 2*ncht .and. mod(is,2) == 0) rr = rr + 0.5d0*cht_qs(is/2)*slab_l(is)*pr(is)*re
             call robin_weights(1d0/slab_l(is), rr, b1+b2, b1-b2, cs, cs2, g1, g2, cw1, cw2)
          else
             call neumann_weights(tbc(is), cs, cs2, g1, g2, cw1, cw2)
          end if
          tht = tht + cw1*tmp + cw2*dtht
       end if
       call cheb_d_at_pm1(ny, 1, tht, cp1, cp2)
       call dcheb_c(ny, 1, tht, dtht)
       um(:,4+2*is-1) = tht
       um(:,4+2*is)   = dtht
       c3 = c1*pr(is); c4 = c2*pr(is)
       call dcheb_c(ny, 1, dtht, tmp)
       do y = 1, ny
          puw(y,2+is) = -real(tmp(y),dp) - c3*real(tht(y),dp) - c4*huw(y,2+is)
       end do
    end do

    ! diagnostics
    call cheb_at_p1(ny, 1, d1, cs); dudy_upp = real(cs,dp)
    call cheb_at_m1(ny, 1, d1, cs); dudy_low = real(cs,dp)
    ubulk = 0d0
    do y = 1, ny, 2
       ubulk = ubulk - real(uw1(y),dp)*2d0/real((y-1)**2-1,dp)
    end do
    ubulk = 0.5d0*ubulk
    ucl = 0d0
    do y = 1, ny, 2
       ucl = ucl + real(uw1(y),dp)*real((-1)**((y-1)/2),dp)
    end do
  end subroutine mean_step

  !=====================================================================
  ! Linear (implicit) part of a substep and partial right-hand sides for
  ! the next one (linearbl.f, Chebyshev-tau branch).
  !=====================================================================
  subroutine linear_step(an, bn, anp1, bnp1)
    real(dp), intent(in) :: an, bn, anp1, bnp1
    integer :: z0, nzl, x, z, zg, j, is, ip, isl, ld
    real(dp) :: a, b, k2, k2i, lam, lam3, c1, c1n, c2n, c3, c4, fact, hnorm
    real(dp) :: m11, m13, m31, m33, det, gn1, gn2, skc
    complex(dp) :: ia, ib, s1, s2, s3, cc, cv1, cv2, ch1, ch2, cg1, cg2, cf1, cf2
    complex(dp) :: sv, sh1, sh2, so, soh, bd1, bd3, a1, a3
    logical :: ismean, lsps

    ! SPNL build: the fields on the collocation points are needed for the nonlinear term only,
    ! their transform is done in single precision.  Before a field is written exact_fields
    ! transforms the velocities and scalars again in double precision from the coefficients,
    ! which the work arrays still hold if all of z is one slab.
    lsps = spnl .and. nzb == nz
    ld = nkx*nzb
    hnorm = 1d0/(real(nxp,dp)*real(nzp,dp))
    c1  = 2d0*re/(an+bn)*an
    c1n = 2d0*re/(anp1+bnp1)
    c2n = 2d0*re*bnp1/(anp1+bnp1)

    call ptic()
    do z0 = 0, nz-1, nzb
       nzl = min(nzb, nz-z0)

       ! nonlinear terms -> Chebyshev space, normalised
       call dct_fwd(nzl, z0, u(1,1,1,1), h1, hnorm, spnl)
       call dct_fwd(nzl, z0, u(1,1,1,2), h2, hnorm, spnl)
       call dct_fwd(nzl, z0, u(1,1,1,3), h3, hnorm, spnl)
       do is = 1, nsc
          call dct_fwd(nzl, z0, th(1,1,1,is), hth(1,1,1,is), hnorm, spnl)
       end do

       ! wavenumber zero is solved on the host
       if (z0 == 0) then
          !$acc parallel loop present(hm, h1, h3, hth)
          do j = 1, ny
             hm(j,1) = h1(1,1,j)
             hm(j,2) = h3(1,1,j)
             !$acc loop seq
             do is = 1, nsc
                hm(j,2+is) = hth(1,1,j,is)
             end do
          end do
          !$acc update host(hm)
          call mean_step(an, bn, anp1, bnp1)
          !$acc update device(um)
          call ptoc(12)
       end if

       if (ibc == 0 .and. slip_len <= 0d0) then
          call modes_fast(z0, nzl, an, bn, anp1, bnp1)
       else
       !$acc parallel loop collapse(2) default(present) &
       !$acc   private(zg,a,b,k2,k2i,lam,lam3,ia,ib,s1,s2,s3,cc,cv1,cv2,ch1,ch2,cg1,cg2) &
       !$acc   private(sv,sh1,sh2,so,soh,bd1,bd3,a1,a3,m11,m13,m31,m33,det,fact,c3,c4,ismean,ip,isl,gn1,gn2,cf1,cf2,skc)
       do z = 1, nzl
          do x = 1, nkx
             zg = z0 + z
             if (zg == nz/2+1) then
                ! oddball mode: not advanced, kept at zero
                !$acc loop seq
                do j = 1, ny
                   h1(x,z,j) = 0d0; v(x,z,j) = 0d0; h3(x,z,j) = 0d0
                   ox(x,z,j) = 0d0; oz(x,z,j) = 0d0
                   pv(x,zg,j) = 0d0; pomy(x,zg,j) = 0d0
                end do
                !$acc loop seq
                do is = 1, nsc
                   !$acc loop seq
                   do j = 1, ny
                      thc(x,z,j,is) = 0d0; dthc(x,z,j,is) = 0d0; pth(x,zg,j,is) = 0d0
                   end do
                end do
                !$acc loop seq
                do ip = 1, ncht
                   !$acc loop seq
                   do j = 1, ny
                      lthc(x,z,j,ip) = 0d0
                   end do
                end do
             else
                a = alfa(x); b = beta(zg)
                k2 = a*a + b*b
                ismean = (x == 1 .and. zg == 1)
                if (ismean) then
                   k2i = 0d0
                else
                   k2i = 1d0/k2
                end if
                ia = iu*a; ib = iu*b

                ! hv = -(d/dy(i*alfa*H1+i*beta*H3) + k2*H2), homy = i*beta*H1 - i*alfa*H3
                !$acc loop seq
                do j = 1, ny
                   w1(x,z,j)   = ia*h1(x,z,j) + ib*h3(x,z,j)
                   homy(x,z,j) = ib*h1(x,z,j) - ia*h3(x,z,j)
                end do
                call dcheb_c(ny, ld, w1(x,z,1), w2(x,z,1))
                !$acc loop seq
                do j = 1, ny
                   hv(x,z,j) = -(w2(x,z,j) + k2*h2(x,z,j))
                end do
                ! complete right-hand sides fv -> w1, fomy -> w2
                if (ismean) then
                   !$acc loop seq
                   do j = 1, ny
                      w1(x,z,j) = 0d0; w2(x,z,j) = 0d0
                   end do
                else
                   !$acc loop seq
                   do j = 1, ny
                      w1(x,z,j) = pv(x,zg,j)   - c1*hv(x,z,j)
                      w2(x,z,j) = pomy(x,zg,j) - c1*homy(x,z,j)
                   end do
                end if

                ! (D2-lam2) phi = fv ; phih (bc 1,1) ; (D2-lam2) omy = fomy
                lam = k2 + 2d0*re/(an+bn)
                call tau_factor(ny, ld, lam, cm(x,z,1), di(x,z,1), dr(x,z,1))
                call tau_solve(ny, ld, lam, cm(x,z,1), di(x,z,1), dr(x,z,1), 0d0, 0d0, 0, &
                               w1(x,z,1), ph(x,z,1))
                call tau_solve(ny, ld, lam, cm(x,z,1), di(x,z,1), dr(x,z,1), 1d0, 1d0, 1, &
                               w1(x,z,1), phh(x,z,1))
                call tau_solve(ny, ld, lam, cm(x,z,1), di(x,z,1), dr(x,z,1), 0d0, 0d0, 0, &
                               w2(x,z,1), omy(x,z,1))
                call dcheb_c(ny, ld, phh(x,z,1), domyh(x,z,1))
                if (slip_len > 0d0 .and. .not. ismean) then
                   ! slip walls: omy -+ slip_len d(omy)/dy = 0 at y = +-1 with the even and odd parts of phh
                   call cheb_d_at_pm1(ny, ld, phh(x,z,1), cv1, cv2)
                   gn1 = 0.5d0*real(cv1 - cv2,dp); gn2 = 0.5d0*real(cv1 + cv2,dp)
                   call cheb_d_at_pm1(ny, ld, omy(x,z,1), cv1, cv2)
                   ch1 = slip_len*(cv2 - cv1)/(2d0*(1d0 + slip_len*gn1))
                   ch2 = -slip_len*(cv1 + cv2)/(2d0*(1d0 + slip_len*gn2))
                   !$acc loop seq
                   do j = 1, ny, 2
                      omy(x,z,j) = omy(x,z,j) + ch1*phh(x,z,j)
                   end do
                   !$acc loop seq
                   do j = 2, ny, 2
                      omy(x,z,j) = omy(x,z,j) + ch2*phh(x,z,j)
                   end do
                end if

                ! scalars: (D2-lam3) theta = fth
                !$acc loop seq
                do is = 1, nsc
                   fact = 2d0*pr(is)*re*an/(an+bn)
                   if (ismean) then
                      !$acc loop seq
                      do j = 1, ny
                         w1(x,z,j) = 0d0
                      end do
                   else
                      !$acc loop seq
                      do j = 1, ny
                         w1(x,z,j) = pth(x,zg,j,is) - fact*hth(x,z,j,is)
                      end do
                   end if
                   lam3 = k2 + 2d0*pr(is)*re/(an+bn)
                   call tau_factor(ny, ld, lam3, cm(x,z,1), di(x,z,1), dr(x,z,1))
                   call tau_solve(ny, ld, lam3, cm(x,z,1), di(x,z,1), dr(x,z,1), 0d0, 0d0, 0, &
                                  w1(x,z,1), thc(x,z,1,is))
                   if (tbc(is) /= 0 .and. .not. ismean) then
                      ! zero-flux wall(s): add the homogeneous solutions (w1, w2 are free here)
                      call tau_solve(ny, ld, lam3, cm(x,z,1), di(x,z,1), dr(x,z,1), 1d0, 0d0, 1, &
                                     w1(x,z,1), w2(x,z,1))
                      call cheb_d_at_pm1(ny, ld, w2(x,z,1), cv1, cv2); gn1 = real(cv1,dp)
                      call tau_solve(ny, ld, lam3, cm(x,z,1), di(x,z,1), dr(x,z,1), 0d0, 1d0, 1, &
                                     w2(x,z,1), w1(x,z,1))
                      call cheb_d_at_pm1(ny, ld, w1(x,z,1), cv1, cv2); gn2 = real(cv1,dp)
                      call cheb_d_at_pm1(ny, ld, thc(x,z,1,is), cv1, cv2)
                      if (tfx(is) > 0d0) then
                         ! wall gradient = tfx * wall gradient of the fluid field of the pair (new time level)
                         call cheb_d_at_pm1(ny, ld, thc(x,z,1,is-1), cf1, cf2)
                         cv1 = cv1 - tfx(is)*cf1; cv2 = cv2 - tfx(is)*cf2
                      end if
                      if (tbc(is) == 4) then
                         ! slab behind the walls: steady conduction of this wavenumber, k coth(k L)
                         skc = sqrt(k2)
                         call robin_weights(skc/tanh(skc*slab_l(is)), 0d0, 0d0, 0d0, cv1, cv2, gn1, gn2, ch1, ch2)
                      else
                         call neumann_weights(tbc(is), cv1, cv2, gn1, gn2, ch1, ch2)
                      end if
                      !$acc loop seq
                      do j = 1, ny
                         thc(x,z,j,is) = thc(x,z,j,is) + ch1*w2(x,z,j) + ch2*w1(x,z,j)
                      end do
                   end if
                   call dcheb_c(ny, ld, thc(x,z,1,is), dthc(x,z,1,is))
                end do

                ! (D2-k2) v = phi ; vh from phih ; vh2 homogeneous with bc (1,1)
                call tau_factor(ny, ld, k2, cm(x,z,1), di(x,z,1), dr(x,z,1))
                call tau_solve(ny, ld, k2, cm(x,z,1), di(x,z,1), dr(x,z,1), 0d0, 0d0, 0, &
                               ph(x,z,1), v(x,z,1))
                call tau_solve(ny, ld, k2, cm(x,z,1), di(x,z,1), dr(x,z,1), 0d0, 0d0, 0, &
                               phh(x,z,1), vh(x,z,1))
                call tau_solve(ny, ld, k2, cm(x,z,1), di(x,z,1), dr(x,z,1), 1d0, 1d0, 1, &
                               ph(x,z,1), vh2(x,z,1))
                call dcheb_c(ny, ld, v(x,z,1),   dv(x,z,1))
                call dcheb_c(ny, ld, vh(x,z,1),  w1(x,z,1))
                call dcheb_c(ny, ld, vh2(x,z,1), w2(x,z,1))

                if (slip_len > 0d0) then
                ! slip walls: dv/dy +- slip_len d2v/dy2 = 0 at y = +-1, d2v/dy2 = phi there (v = 0)
                s1 = 0d0; s2 = 0d0; s3 = 0d0; cc = 0d0
                !$acc loop seq
                do j = 1, ny, 2
                   s1 = s1 + dv(x,z,j); s2 = s2 + w1(x,z,j)
                end do
                !$acc loop seq
                do j = 2, ny, 2
                   s3 = s3 + ph(x,z,j); cc = cc + phh(x,z,j)
                end do
                cv2 = -(s1 + slip_len*s3)/(s2 + slip_len*cc)
                s1 = 0d0; s2 = 0d0; s3 = 0d0; cc = 0d0
                !$acc loop seq
                do j = 2, ny, 2
                   s1 = s1 + dv(x,z,j); s2 = s2 + w1(x,z,j)
                end do
                !$acc loop seq
                do j = 1, ny, 2
                   s3 = s3 + ph(x,z,j); cc = cc + phh(x,z,j)
                end do
                cv1 = -(s1 + slip_len*s3)/(s2 + slip_len*cc)
                !$acc loop seq
                do j = 1, ny, 2
                   v(x,z,j) = v(x,z,j) + cv1*vh(x,z,j)
                end do
                !$acc loop seq
                do j = 2, ny, 2
                   v(x,z,j) = v(x,z,j) + cv2*vh(x,z,j)
                end do
                else
                ! impose dv/dy = 0 at both walls using the parity of the
                ! solutions (sums over even / odd coefficients of d/dy)
                s1 = 0d0; s2 = 0d0; s3 = 0d0
                !$acc loop seq
                do j = 1, ny, 2
                   s1 = s1 + dv(x,z,j); s2 = s2 + w1(x,z,j); s3 = s3 + w2(x,z,j)
                end do
                cc = 1d0/s2
                cv2 = -s1*cc; cg2 = -s3*cc; ch2 = cc
                s1 = 0d0; s2 = 0d0; s3 = 0d0
                !$acc loop seq
                do j = 2, ny, 2
                   s1 = s1 + dv(x,z,j); s2 = s2 + w1(x,z,j); s3 = s3 + w2(x,z,j)
                end do
                cc = 1d0/s2
                cv1 = -s1*cc; cg1 = -s3*cc; ch1 = cc
                !$acc loop seq
                do j = 1, ny, 2
                   v(x,z,j)   = v(x,z,j)   + cv1*vh(x,z,j)
                   vh2(x,z,j) = vh2(x,z,j) + cg1*vh(x,z,j)
                   vh(x,z,j)  = vh(x,z,j)*ch1
                end do
                !$acc loop seq
                do j = 2, ny, 2
                   v(x,z,j)   = v(x,z,j)   + cv2*vh(x,z,j)
                   vh2(x,z,j) = vh2(x,z,j) + cg2*vh(x,z,j)
                   vh(x,z,j)  = vh(x,z,j)*ch2
                end do

                end if

                ! boundary conditions on u,w at the upper boundary.
                ! ibc=0 (no slip): the particular solution already fulfils
                ! them, the homogeneous solutions get zero weight.
                ! ibc=4 (free slip): du/dy = dw/dy = 0, v = 0 at y=+1
                ! (evald.f, evalbc.f, solvbc.f)
                if (ibc == 4 .and. .not. ismean) then
                   call dcheb_c(ny, ld, v(x,z,1),  w1(x,z,1))
                   call dcheb_c(ny, ld, w1(x,z,1), w2(x,z,1))
                   call cheb_at_p1(ny, ld, w2(x,z,1), sv)
                   call dcheb_c(ny, ld, vh(x,z,1), w1(x,z,1))
                   call dcheb_c(ny, ld, w1(x,z,1), w2(x,z,1))
                   call cheb_at_p1(ny, ld, w2(x,z,1), sh1)
                   call dcheb_c(ny, ld, omy(x,z,1), domy(x,z,1))
                   call cheb_at_p1(ny, ld, domy(x,z,1), so)
                   call cheb_at_p1(ny, ld, domyh(x,z,1), soh)
                   bd1 = -iu*(ia*sv - ib*so)*k2i
                   bd3 = -iu*(ib*sv + ia*so)*k2i
                   m11 = a*real(sh1,dp)*k2i;  m13 = -b*real(soh,dp)*k2i
                   m31 = b*real(sh1,dp)*k2i;  m33 =  a*real(soh,dp)*k2i
                   det = m11*m33 - m13*m31
                   a1 = (bd1*m33 - m13*bd3)/det
                   a3 = (m11*bd3 - m31*bd1)/det
                   !$acc loop seq
                   do j = 1, ny
                      omy(x,z,j) = omy(x,z,j) - a3*phh(x,z,j)
                      v(x,z,j)   = v(x,z,j)   - a1*vh(x,z,j)
                   end do
                end if

                ! derivatives, phi from its definition, u, w, omx, omz
                call dcheb_c(ny, ld, omy(x,z,1), domy(x,z,1))
                call dcheb_c(ny, ld, v(x,z,1),   dv(x,z,1))
                call dcheb_c(ny, ld, dv(x,z,1),  w1(x,z,1))
                !$acc loop seq
                do j = 1, ny
                   ph(x,z,j) = w1(x,z,j) - k2*v(x,z,j)
                   h1(x,z,j) = (ia*dv(x,z,j)   - ib*omy(x,z,j))*k2i
                   h3(x,z,j) = (ia*omy(x,z,j)  + ib*dv(x,z,j))*k2i
                   oz(x,z,j) = (ib*domy(x,z,j) - ia*ph(x,z,j))*k2i
                   ox(x,z,j) = (ia*domy(x,z,j) + ib*ph(x,z,j))*k2i
                end do

                ! partial right-hand sides for the next substep
                call dcheb_c(ny, ld, ph(x,z,1), w1(x,z,1))
                call dcheb_c(ny, ld, w1(x,z,1), w2(x,z,1))
                call dcheb_c(ny, ld, domy(x,z,1), w1(x,z,1))
                !$acc loop seq
                do j = 1, ny
                   pv(x,zg,j)   = -w2(x,z,j) + (k2-c1n)*ph(x,z,j)  - c2n*hv(x,z,j)
                   pomy(x,zg,j) = -w1(x,z,j) + (k2-c1n)*omy(x,z,j) - c2n*homy(x,z,j)
                end do
                !$acc loop seq
                do is = 1, nsc
                   c3 = c1n*pr(is); c4 = c2n*pr(is)
                   call dcheb_c(ny, ld, dthc(x,z,1,is), w1(x,z,1))
                   !$acc loop seq
                   do j = 1, ny
                      pth(x,zg,j,is) = -w1(x,z,j) + (k2-c3)*thc(x,z,j,is) - c4*hth(x,z,j,is)
                   end do
                end do

                ! wavenumber zero: take the mean profiles from the host solve
                if (ismean) then
                   !$acc loop seq
                   do j = 1, ny
                      h1(x,z,j) = um(j,1)
                      v(x,z,j)  = 0d0
                      h3(x,z,j) = um(j,2)
                      ox(x,z,j) = um(j,4)
                      oz(x,z,j) = -um(j,3)
                   end do
                   !$acc loop seq
                   do is = 1, nsc
                      !$acc loop seq
                      do j = 1, ny
                         thc(x,z,j,is)  = um(j,4+2*is-1)
                         dthc(x,z,j,is) = um(j,4+2*is)
                      end do
                   end do
                end if
                ! conjugate heat transfer: Laplacian of the temperature-side field of each pair
                !$acc loop seq
                do ip = 1, ncht
                   isl = lsrc(ip)
                   call dcheb_c(ny, ld, dthc(x,z,1,isl), w1(x,z,1))
                   !$acc loop seq
                   do j = 1, ny
                      lthc(x,z,j,ip) = w1(x,z,j) - k2*thc(x,z,j,isl)
                   end do
                end do
             end if
          end do
       end do
       end if

       call ptoc(11)
       if (mean_slab) then
          !$acc parallel loop collapse(3) present(h1, v, h3, umean)
          do j = 1, ny
             do z = 1, nzl
                do x = 1, nkx
                   umean(x,z0+z,j,1) = umean(x,z0+z,j,1) + h1(x,z,j)
                   umean(x,z0+z,j,2) = umean(x,z0+z,j,2) + v(x,z,j)
                   umean(x,z0+z,j,3) = umean(x,z0+z,j,3) + h3(x,z,j)
                end do
             end do
          end do
       end if
       ! back to the collocation points in y, store
       call dct_bwd(nzl, z0, h1, u(1,1,1,1), lsps)
       call dct_bwd(nzl, z0, v, u(1,1,1,2), lsps)
       call dct_bwd(nzl, z0, h3, u(1,1,1,3), lsps)
       call dct_bwd(nzl, z0, ox, omx(1,1,1), spnl)
       call dct_bwd(nzl, z0, oz, omz(1,1,1), spnl)
       do is = 1, nsc
          call dct_bwd(nzl, z0, thc(1,1,1,is), th(1,1,1,is), lsps)
          call dct_bwd(nzl, z0, dthc(1,1,1,is), dth(1,1,1,is), spnl)
       end do
       do ip = 1, ncht
          call dct_bwd(nzl, z0, lthc(1,1,1,ip), lth(1,1,1,ip), spnl)
       end do
    end do
    if (mean_slab) mean_n = mean_n + 1d0
    lin_done = .true.
  end subroutine linear_step

  !=====================================================================
  ! SPNL build: velocities and scalars on the collocation points in double
  ! precision (see linear_step); to be called before they are written.
  !=====================================================================
  subroutine exact_fields()
    integer :: is
    if (.not. (spnl .and. nzb == nz .and. lin_done)) return
    call dct_bwd(nz, 0, h1, u(1,1,1,1), .false.)
    call dct_bwd(nz, 0, v,  u(1,1,1,2), .false.)
    call dct_bwd(nz, 0, h3, u(1,1,1,3), .false.)
    do is = 1, nsc
       call dct_bwd(nz, 0, thc(1,1,1,is), th(1,1,1,is), .false.)
    end do
  end subroutine exact_fields

  !=====================================================================
  ! The implicit step of all wavenumbers of a z-slab for no-slip walls
  ! (ibc = 0): the same equations and arithmetic as the general loop in
  ! linear_step, but with the recurrences along y fused into six sweeps
  ! for the velocities and three per scalar instead of about fifty.  The
  ! sweeps of one wavenumber run sequentially on one GPU thread and are
  ! bound by memory access, so their number sets the cost.
  !   - right-hand sides, derivative of i alfa H1 + i beta H3:  one sweep
  !   - each Helmholtz solve: tau_up (backward) and a forward sweep; phi
  !     and omy together, then v and the homogeneous solution vh together
  !   - dv/dy = 0 at the walls from the sums of k^2 v_k over even and odd
  !     k (the wall derivatives; the general loop sums the coefficients of
  !     dv/dy, which is the same number up to rounding)
  !   - v, u, w, vorticities and the partial right-hand sides: one sweep
  ! Storage: ph holds fv, phi and then v before the correction; phh the
  ! homogeneous phi and then vh; di the homogeneous solution of a scalar.
  !=====================================================================
  subroutine modes_fast(z0, nzl, an, bn, anp1, bnp1)
    integer, intent(in) :: z0, nzl
    real(dp), intent(in) :: an, bn, anp1, bnp1
    integer :: x, z, zg, j, is, ip, ld
    real(dp) :: a, b, k2, k2i, lam, lam3, c1, c1n, c2n, c3, c4, fact, d1, d2, q, cmj, r1, r2, rj, gn1, gn2, skc
    real(dp) :: peh, poh
    complex(dp) :: ia, ib, t1, t3, gj, gp, hy, dgj, dg1, dg2, hvj
    complex(dp) :: a1, a2, aj, b1, b2, bj, pev, pov, cv1, cv2, cvj
    complex(dp) :: vj, vp, dvj, dv1, dv2, d2vj, d2v2, d2v1, phj, php, dphj, dph1, dph2, d2phj, d2ph1, d2ph2
    complex(dp) :: oj, op, doj, do1, do2, d2oj, d2o1, d2o2
    complex(dp) :: sp, sm, cp1, cp2, ch1, ch2, tj, tp, dtj, dt1, dt2, etj, et1, et2
    logical :: ismean, lneu, llap

    ld = nkx*nzb
    c1  = 2d0*re/(an+bn)*an
    c1n = 2d0*re/(anp1+bnp1)
    c2n = 2d0*re*bnp1/(anp1+bnp1)

    !$acc parallel loop collapse(2) default(present) &
    !$acc   private(zg,a,b,k2,k2i,lam,lam3,c3,c4,fact,d1,d2,q,cmj,r1,r2,rj,gn1,gn2,peh,poh,ia,ib,t1,t3,gj,gp,hy,dgj,dg1,dg2,hvj) &
    !$acc   private(a1,a2,aj,b1,b2,bj,pev,pov,cv1,cv2,cvj,vj,vp,dvj,dv1,dv2,d2vj,d2v2,d2v1,phj,php,dphj,dph1,dph2,d2phj,d2ph1,d2ph2) &
    !$acc   private(oj,op,doj,do1,do2,d2oj,d2o1,d2o2,sp,sm,cp1,cp2,ch1,ch2,tj,tp,dtj,dt1,dt2,etj,et1,et2,ismean,lneu,llap,ip,skc)
    do z = 1, nzl
       do x = 1, nkx
          zg = z0 + z
          ismean = (x == 1 .and. zg == 1)
          if (zg == nz/2+1) then
             ! oddball mode: not advanced, kept at zero
             !$acc loop seq
             do j = 1, ny
                h1(x,z,j) = 0d0; v(x,z,j) = 0d0; h3(x,z,j) = 0d0
                ox(x,z,j) = 0d0; oz(x,z,j) = 0d0
                pv(x,zg,j) = 0d0; pomy(x,zg,j) = 0d0
             end do
             !$acc loop seq
             do is = 1, nsc
                !$acc loop seq
                do j = 1, ny
                   thc(x,z,j,is) = 0d0; dthc(x,z,j,is) = 0d0; pth(x,zg,j,is) = 0d0
                end do
             end do
             !$acc loop seq
             do ip = 1, ncht
                !$acc loop seq
                do j = 1, ny
                   lthc(x,z,j,ip) = 0d0
                end do
             end do
          else if (ismean) then
             ! wavenumber zero: the mean profiles from the host solve
             !$acc loop seq
             do j = 1, ny
                h1(x,z,j) = um(j,1)
                v(x,z,j)  = 0d0
                h3(x,z,j) = um(j,2)
                ox(x,z,j) = um(j,4)
                oz(x,z,j) = -um(j,3)
                pv(x,zg,j) = 0d0; pomy(x,zg,j) = 0d0
             end do
             !$acc loop seq
             do is = 1, nsc
                c4 = c2n*pr(is)
                llap = .false.
                if (is <= 2*ncht) llap = lsrc((is+1)/2) == is
                dt1 = 0d0; dt2 = 0d0; tp = 0d0
                !$acc loop seq
                do j = ny, 1, -1
                   tj = um(j,4+2*is)
                   thc(x,z,j,is)  = um(j,4+2*is-1)
                   dthc(x,z,j,is) = tj
                   pth(x,zg,j,is) = -c4*hth(x,z,j,is)
                   dtj = dt2 + 2d0*real(j,dp)*tp
                   if (j == 1) dtj = 0.5d0*dtj
                   if (llap) lthc(x,z,j,(is+1)/2) = dtj
                   dt2 = dt1; dt1 = dtj; tp = tj
                end do
             end do
          else
             a = alfa(x); b = beta(zg)
             k2 = a*a + b*b
             k2i = 1d0/k2
             ia = iu*a; ib = iu*b

             ! hv = -(d/dy(i*alfa*H1+i*beta*H3) + k2*H2), homy = i*beta*H1 - i*alfa*H3,
             ! complete right-hand sides fv -> ph, fomy -> omy
             dg1 = 0d0; dg2 = 0d0; gp = 0d0
             !$acc loop seq
             do j = ny, 1, -1
                t1 = h1(x,z,j); t3 = h3(x,z,j)
                ! i*alfa*H1 + i*beta*H3 and i*beta*H1 - i*alfa*H3 (written out: half the multiplications)
                gj = cmplx(-a*aimag(t1) - b*aimag(t3), a*real(t1,dp) + b*real(t3,dp), dp)
                hy = cmplx(-b*aimag(t1) + a*aimag(t3), b*real(t1,dp) - a*real(t3,dp), dp)
                dgj = dg2 + 2d0*real(j,dp)*gp
                if (j == 1) dgj = 0.5d0*dgj
                hvj = -(dgj + k2*h2(x,z,j))
                hv(x,z,j) = hvj
                homy(x,z,j) = hy
                ph(x,z,j)  = pv(x,zg,j)   - c1*hvj
                omy(x,z,j) = pomy(x,zg,j) - c1*hy
                dg2 = dg1; dg1 = dgj; gp = gj
             end do

             ! (D2-lam) phi = fv ; (D2-lam) omy = fomy ; phih homogeneous with bc (1,1)
             lam = k2 + 2d0*re/(an+bn)
             call tau_up(ny, ld, lam, 2, ph(x,z,1), omy(x,z,1), cm(x,z,1), d1, d2, ttau)
             a2 = ph(x,z,1); a1 = ph(x,z,2); b2 = omy(x,z,1); b1 = omy(x,z,2); r2 = d1; r1 = d2
             phh(x,z,1) = d1; phh(x,z,2) = d2
             !$acc loop seq
             do j = 3, ny
                cmj = cm(x,z,j-2)
                aj = ph(x,z,j)  - cmj*a2
                bj = omy(x,z,j) - cmj*b2
                rj = -(cmj*r2)
                ph(x,z,j) = aj; omy(x,z,j) = bj; phh(x,z,j) = rj
                a2 = a1; a1 = aj; b2 = b1; b1 = bj; r2 = r1; r1 = rj
             end do

             ! (D2-k2) v = phi ; vh from phih (in place in ph, phh)
             call tau_up(ny, ld, k2, 2, ph(x,z,1), phh(x,z,1), cm(x,z,1), d1, d2, ttau)
             a2 = ph(x,z,1); a1 = ph(x,z,2); b2 = phh(x,z,1); b1 = phh(x,z,2)
             ! wall derivatives: sums of k^2 x_k over even k (pe) and odd k (po)
             pev = 0d0; pov = a1; peh = 0d0; poh = real(b1,dp)
             !$acc loop seq
             do j = 3, ny
                cmj = cm(x,z,j-2)
                aj = ph(x,z,j)  - cmj*a2
                bj = phh(x,z,j) - cmj*b2
                ph(x,z,j) = aj; phh(x,z,j) = bj
                q = real(j-1,dp)**2
                if (mod(j,2) == 1) then
                   pev = pev + q*aj; peh = peh + q*real(bj,dp)
                else
                   pov = pov + q*aj; poh = poh + q*real(bj,dp)
                end if
                a2 = a1; a1 = aj; b2 = b1; b1 = bj
             end do
             ! dv/dy = 0 at both walls: weights of vh for the even and the odd coefficients
             cv1 = -pev*(1d0/peh)
             cv2 = -pov*(1d0/poh)

             ! v, derivatives, phi from its definition, u, w, omx, omz and the
             ! partial right-hand sides for the next substep
             vp = 0d0; dv1 = 0d0; dv2 = 0d0; d2v1 = 0d0; d2v2 = 0d0
             php = 0d0; dph1 = 0d0; dph2 = 0d0; d2ph1 = 0d0; d2ph2 = 0d0
             op = 0d0; do1 = 0d0; do2 = 0d0; d2o1 = 0d0; d2o2 = 0d0
             !$acc loop seq
             do j = ny, 1, -1
                cvj = cv2; if (mod(j,2) == 1) cvj = cv1
                vj = ph(x,z,j) + cvj*real(phh(x,z,j),dp)
                oj = omy(x,z,j)
                q = 2d0*real(j,dp)
                dvj   = dv2   + q*vp
                d2vj  = d2v2  + q*dv1
                doj   = do2   + q*op
                d2oj  = d2o2  + q*do1
                if (j == 1) then
                   dvj = 0.5d0*dvj; d2vj = 0.5d0*d2vj; doj = 0.5d0*doj; d2oj = 0.5d0*d2oj
                end if
                phj   = d2vj - k2*vj
                dphj  = dph2  + q*php
                d2phj = d2ph2 + q*dph1
                if (j == 1) d2phj = 0.5d0*d2phj
                v(x,z,j)  = vj
                ! (ia*dv - ib*omy)/k2, (ia*omy + ib*dv)/k2, (ib*domy - ia*phi)/k2, (ia*domy + ib*phi)/k2
                h1(x,z,j) = cmplx((-a*aimag(dvj) + b*aimag(oj))*k2i,  (a*real(dvj,dp) - b*real(oj,dp))*k2i, dp)
                h3(x,z,j) = cmplx((-a*aimag(oj)  - b*aimag(dvj))*k2i, (a*real(oj,dp)  + b*real(dvj,dp))*k2i, dp)
                oz(x,z,j) = cmplx((-b*aimag(doj) + a*aimag(phj))*k2i, (b*real(doj,dp) - a*real(phj,dp))*k2i, dp)
                ox(x,z,j) = cmplx((-a*aimag(doj) - b*aimag(phj))*k2i, (a*real(doj,dp) + b*real(phj,dp))*k2i, dp)
                pv(x,zg,j)   = -d2phj + (k2-c1n)*phj - c2n*hv(x,z,j)
                pomy(x,zg,j) = -d2oj  + (k2-c1n)*oj  - c2n*homy(x,z,j)
                vp = vj; dv2 = dv1; dv1 = dvj; d2v2 = d2v1; d2v1 = d2vj
                php = phj; dph2 = dph1; dph1 = dphj; d2ph2 = d2ph1; d2ph1 = d2phj
                op = oj; do2 = do1; do1 = doj; d2o2 = d2o1; d2o1 = d2oj
             end do

             ! scalars: (D2-lam3) theta = fth
             cp1 = 0d0; cp2 = 0d0
             !$acc loop seq
             do is = 1, nsc
                fact = 2d0*pr(is)*re*an/(an+bn)
                lam3 = k2 + 2d0*pr(is)*re/(an+bn)
                c3 = c1n*pr(is); c4 = c2n*pr(is)
                lneu = tbc(is) /= 0
                llap = .false.
                if (is <= 2*ncht) llap = lsrc((is+1)/2) == is
                !$acc loop seq
                do j = 1, ny
                   thc(x,z,j,is) = pth(x,zg,j,is) - fact*hth(x,z,j,is)
                end do
                call tau_up(ny, ld, lam3, 1, thc(x,z,1,is), thc(x,z,1,is), cm(x,z,1), d1, d2, ttau)
                ! forward sweep; wall derivatives sp (y=+1), sm (y=-1); homogeneous solution
                ! in di (odd-index part: bc (1,0), wall derivatives +-gn1; even: (0,1), gn2)
                a2 = thc(x,z,1,is); a1 = thc(x,z,2,is); r2 = d1; r1 = d2
                sp = a1; sm = a1; gn1 = 0d0; gn2 = d2
                di(x,z,1) = d1; di(x,z,2) = d2
                !$acc loop seq
                do j = 3, ny
                   cmj = cm(x,z,j-2)
                   aj = thc(x,z,j,is) - cmj*a2
                   thc(x,z,j,is) = aj
                   q = real(j-1,dp)**2
                   sp = sp + q*aj
                   if (mod(j,2) == 0) then
                      sm = sm + q*aj
                   else
                      sm = sm - q*aj
                   end if
                   if (lneu) then
                      rj = -(cmj*r2)
                      di(x,z,j) = rj
                      if (mod(j,2) == 1) then
                         gn1 = gn1 + q*rj
                      else
                         gn2 = gn2 + q*rj
                      end if
                      r2 = r1; r1 = rj
                   end if
                   a2 = a1; a1 = aj
                end do
                ch1 = 0d0; ch2 = 0d0
                if (lneu) then
                   ! zero-flux wall(s): add the homogeneous solutions
                   cv1 = sp; cv2 = sm
                   if (tfx(is) > 0d0) then
                      ! wall gradient = tfx * wall gradient of the fluid field of the pair (new time level)
                      cv1 = cv1 - tfx(is)*cp1; cv2 = cv2 - tfx(is)*cp2
                   end if
                   if (tbc(is) == 4) then
                      ! slab behind the walls: steady conduction of this wavenumber, k coth(k L)
                      skc = sqrt(k2)
                      call robin_weights(skc/tanh(skc*slab_l(is)), 0d0, 0d0, 0d0, cv1, cv2, gn1, gn2, ch1, ch2)
                   else
                      call neumann_weights(tbc(is), cv1, cv2, gn1, gn2, ch1, ch2)
                   end if
                   sp = sp + ch1*gn1 + ch2*gn2
                   sm = sm - ch1*gn1 + ch2*gn2
                end if
                cp1 = sp; cp2 = sm
                ! derivative, partial right-hand side, Laplacian for the conjugate heat transfer
                tp = 0d0; dt1 = 0d0; dt2 = 0d0; et1 = 0d0; et2 = 0d0
                !$acc loop seq
                do j = ny, 1, -1
                   tj = thc(x,z,j,is)
                   if (lneu) then
                      if (mod(j,2) == 1) then
                         tj = tj + ch1*di(x,z,j)
                      else
                         tj = tj + ch2*di(x,z,j)
                      end if
                      thc(x,z,j,is) = tj
                   end if
                   q = 2d0*real(j,dp)
                   dtj = dt2 + q*tp
                   etj = et2 + q*dt1
                   if (j == 1) then
                      dtj = 0.5d0*dtj; etj = 0.5d0*etj
                   end if
                   dthc(x,z,j,is) = dtj
                   pth(x,zg,j,is) = -etj + (k2-c3)*tj - c4*hth(x,z,j,is)
                   if (llap) lthc(x,z,j,(is+1)/2) = etj - k2*tj
                   tp = tj; dt2 = dt1; dt1 = dtj; et2 = et1; et1 = etj
                end do
             end do
          end if
       end do
    end do
  end subroutine modes_fast

end module mod_solver
