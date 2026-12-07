!***********************************************************************
! simson_gpu : GPU port (OpenACC + cuFFT) of the SIMSON "blaq" solver,
!            restricted to temporal plane channel flow (fltype 1).
!
! mod_par : global parameters, sizes, grid and wavenumbers
!
! Conventions follow blaq:
!   x,z Fourier (nx/2 modes in x, nz modes in z, z=nz/2+1 is the unused
!   "oddball" mode), y Chebyshev-Gauss-Lobatto with y=1 the UPPER wall
!   (eta=+1) and y=ny the LOWER wall (eta=-1).
!   3/2 dealiasing in x and z, none in y (nfxd=1,nfyd=0,nfzd=1).
!   Array layout here is f(y,kx,kz) (y fastest).
!***********************************************************************
module mod_par
  implicit none
  integer, parameter :: dp = kind(1d0)
  ! Precision of the nonlinear term (physical-space arrays and their transforms).
  ! Built with -DSPNL it is single: on GPUs whose double-precision arithmetic is
  ! slow (RTX A5000/A6000: about 1/30 of single) the transforms are then about ten
  ! times faster.  The state (Chebyshev coefficients of the partial right-hand
  ! sides) and the implicit solve stay in double precision.
#ifdef SPNL
  integer, parameter :: rp = kind(1.0)
  logical, parameter :: spnl = .true.
#else
  integer, parameter :: rp = dp
  logical, parameter :: spnl = .false.
#endif
  real(dp), parameter :: pi = 3.1415926535897932385_dp
  complex(dp), parameter :: iu = (0d0,1d0)

  ! ---- resolution -----------------------------------------------------
  integer :: nx = 0, ny = 0, nz = 0      ! modes (0 = take from init file)
  integer :: nkx, nxp, nzp, nxh          ! nx/2, 3nx/2, 3nz/2, nxp/2+1
  integer :: nsc = 0                     ! number of passive scalars
  integer :: nyb = 0, nzb = 0            ! slab sizes (nonlinear / linear)

  ! ---- run control (namelist &run) -------------------------------------
  character(len=256) :: init_file = 'init.u', end_file = 'end.u'
  real(dp) :: tmax = 1d30
  integer  :: maxit = 0                  ! max number of FULL time steps (0: off)
  real(dp) :: wallmax = 0d0              ! max wall-clock seconds (0: off)
  real(dp) :: dt = 0d0                   ! >0 fixed, 0 variable, <0 variable with max |dt|
  integer  :: nst = 4                    ! RK stages (3 or 4)
  real(dp) :: cflmaxin = 0.8d0
  integer  :: icfl = 4                   ! CFL evaluated every icfl substeps
  integer  :: ilog = 1                   ! log every ilog full steps
  real(dp) :: tsave_int = 0d0            ! write intermediate fields every tsave_int (0: off)
  integer  :: gpu_id = 0
  integer  :: debug_level = 0

  ! ---- flow (namelist &flow) -------------------------------------------
  logical  :: cflux = .false.            ! .true. constant mass flux, .false. constant pressure gradient
  real(dp) :: retau = 180d0              ! used when cflux=.false.
  real(dp) :: mflux_in = -1d0            ! prescribed flux (cflux=.true.); <0: blaq default 4/3
  real(dp) :: rot = 0d0
  integer  :: ibc = 0                    ! 0: no-slip upper wall (full channel), 4: free-slip (open channel)
  real(dp) :: re_in = 0d0                ! >0: override Reynolds number of init file

  ! ---- scalar (namelist &scalar) ---------------------------------------
  integer, parameter :: mxsc = 16, mxcht = mxsc/2
  real(dp) :: pr(mxsc) = 0.71d0
  real(dp) :: theta_low(mxsc) = 0d0, theta_upp(mxsc) = 0d0
  real(dp) :: source_u(mxsc) = 1d0       ! blaq (Yang): scalar source term = +u ; 0 switches it off
  real(dp) :: source_c(mxsc) = 0d0       ! uniform scalar source (added to source_u*u)
  real(dp) :: slab_l(mxsc) = 0d0         ! tbc = 4: thickness of the solid slab that continues behind each wall of the box
  real(dp) :: slab_t(mxsc) = 0d0         ! tbc = 4: temperature at the outer surface of that slab
  integer  :: tbc(mxsc) = -1             ! walls of the scalar: 0 values theta_low, theta_upp, 1 zero flux at the
                                         ! lower wall, 2 zero flux at the upper wall, 3 zero flux at both;
                                         ! < 0 automatic: values, except for a temperature field of a conjugate
                                         ! heat transfer pair at a wall that lies in the other material (there
                                         ! the field is only a continuation and must not be tied to a wall value)
  ! Conjugate heat transfer with two temperature fields per case (needs
  ! rough_mode = 2).  ncht independent pairs: pair m consists of scalar 2m-1
  ! (fluid temperature, Prandtl number pr(2m-1), source_u(2m-1)) and scalar 2m
  ! (solid temperature) with its own cht_k(m), cht_c(m), cht_qs(m).  Scalars
  ! above 2*ncht are ordinary passive scalars.
  ! Both are solved on the whole domain; each one is physical on its own side
  ! of the surface phi = 0 and is a smooth extension on the other side, forced
  ! there so that at the surface  T_f = T_s  and  k_f dT_f/dn = k_s dT_s/dn.
  logical  :: cht = .false.              ! switch; .true. with ncht = 0 means one pair
  integer  :: ncht = 0                   ! number of fluid/solid pairs (> 0 switches cht on)
  real(dp) :: cht_k(mxcht) = 1d0         ! conductivity ratio k_s/k_f of each pair
  real(dp) :: cht_c(mxcht) = 1d0         ! heat capacity ratio (rho c)_s/(rho c)_f of each pair
  real(dp) :: cht_qs(mxcht) = 0d0        ! uniform heat source in the solid (dT_s/dt = ... + cht_qs)
  ! feedback gains of the temperature coupling.  The integral part needs the
  ! leak rgh_tau (without it the coupled fields drift slowly).  It acts on the
  ! solid field, times min(1, k_s/k_f / (C_s/C_f)) (on a slowly diffusing solid
  ! field it spoils the transient or even the stability), and on the fluid
  ! field where that takes the surface temperature (k_s >= k_f).
  real(dp) :: cht_gain = -1d0            ! proportional gain; < 0: rgh_ampl/2 as for the velocity
  real(dp) :: cht_gain_i = -1d0          ! integral gain; < 0: rgh_ampl2 if rgh_tau > 0 (leaky integral), else 0
  logical  :: cht_xsrc = .true.          ! each field gets the other field's right-hand side in the other material
  integer  :: cht_neu = 1                ! target of the flux-side field in the other material: 1 its own surface
                                         ! value + (k_other/k_own)*(other field - its surface value), 0 cubic through
                                         ! its own values with the surface gradient of the other field (first version,
                                         ! integral part on the solid field only)
  real(dp) :: cht_delta = 0d0            ! thickness of the coupling layer on both sides of the surface;
                                         ! 0: rgh_delta, < 0: |cht_delta| grid cells along the normal

  ! ---- wall roughness by immersed-boundary forcing (namelist &rough) ----
  ! blaq: loctyp = 9 (locf.f).  Inside the roughness (y <= h(x,z) above the
  ! lower wall and, if upper_wall, mirrored below the upper wall) the force
  !   F = -(rgh_ampl/2)*u - rgh_ampl2 * integral(u dt)
  ! is added to the momentum equations (and the same with theta for scalars).
  logical  :: rough = .false.
  character(len=256) :: rough_file = 'rgh_h.bin'
  real(dp) :: rgh_ampl = 0d0             ! read from rough_file
  real(dp) :: rgh_ampl2 = 100d0          ! hard-coded to 100 in blaq
  integer  :: rgh_maxyn = 0              ! read from rough_file
  logical  :: upper_wall = .true.        ! hard-coded .true. in blaq
  ! rough_mode = 0 : blaq (sharp mask, target velocity 0 on every collocation
  !                  point with y <= h; first-order "staircase" surface)
  ! rough_mode = 1 : higher-order surface representation after Mohd-Yusof
  !                  (CTR Annual Research Briefs 1998): inside the body, in a
  !                  layer of thickness rgh_delta below the surface, the target
  !                  is the reversed velocity of the mirror point above the
  !                  surface, -S(eta)*u(mirror), eta = depth/rgh_delta, so that
  !                  the velocity passes through zero AT the surface y = h(x,z),
  !                  wherever it lies between the grid points.  Deeper inside the
  !                  target is 0.  Mirroring and interpolation are done in the
  !                  wall-normal direction only (4-point Lagrange).
  !                  rgh_smooth = 1: S = 1-eta, 2: S = (1+cos(pi*eta))/2
  ! rough_mode = 2 : as rough_mode = 1, but for arbitrary geometry given by a
  !                  signed distance function phi (> 0 fluid, <= 0 solid,
  !                  |grad phi| = 1) on the dealiased physical grid (sdf_file).
  !                  The mirror point of a solid point lies at 2*|phi| along
  !                  the surface normal grad(phi); the velocity there is
  !                  interpolated with 4-point Lagrange polynomials in x, y, z.
  integer  :: rough_mode = 0
  character(len=256) :: sdf_file = 'sdf.bin'
  real(dp), allocatable :: sdf(:,:,:), snx(:,:,:), sny(:,:,:), snz(:,:,:)   ! (nxp,nzp,ny)
  real(dp) :: rgh_delta = 0.05d0
  integer  :: rgh_smooth = 2
  real(dp) :: rgh_ampl_in = -1d0         ! >0: override rgh_ampl of the file
  real(dp) :: rgh_tau = 0d0              ! >0: leak time of the integral term (anti-windup), 0: none (blaq)
  ! rgh_smooth = 4 (mode 2): target = continuation of the fluid velocity by a
  ! polynomial along the surface normal (zero at the surface, rgh_np probes in
  ! the fluid with spacing rgh_hp), cut off inside the layer with a vector
  ! potential so that it stays solenoidal (see nonlin).
  integer  :: rgh_np = 2                 ! number of fluid probes (1 linear, 2 quadratic, 3 cubic continuation)
  real(dp) :: rgh_hp = -1d0               ! probe spacing: > 0 length, < 0 in grid cells along the normal, 0: layer thickness / rgh_np
  integer  :: rgh_cut = 2                ! cutoff W(eta): 1 (1-eta)^3, 2 quintic step (flat at both ends)
  integer  :: rgh_ext = 3                ! 0: odd reflection -g(d), 1: continuation g(-d) of the fitted polynomial,
                                         ! 2: mirror image (tangential odd, normal even), 3: continuation at the wall
                                         ! changing into the mirror image below d = rgh_th2*delta
  real(dp) :: rgh_ff = 1d0                ! rgh_smooth 4: feed-forward of the viscous force of the target
                                         ! (-rgh_ff/Re * second normal derivative of the target; 1: full)
  real(dp) :: rgh_gn = 1d0, rgh_gni = -1d0 ! factors on the proportional / integral gain for the wall-normal
  real(dp) :: rgh_th2 = 0.5d0             ! smooth 4: > 0: own cutoff of the curvature term of the fit over the upper fraction
                                         ! rgh_th2 of the layer (rgh_ext 1: term removed below, rgh_ext 3: sign reversed below)
  integer  :: rgh_lnorm = 1           ! cell measure along the normal: 1: sum |n_i| dx_i, 2: sqrt(sum (n_i dx_i)^2)
  logical  :: rgh_list = .true.         ! smooth 4, two probes: forcing layer as a precomputed list (faster, same result)
  logical  :: rgh_adv = .true.          ! rough_mode 2: .false.: no nonlinear term in the solid, CFL number of the fluid points only
  real(dp) :: rgh_pcos = -2d0             ! smooth 4 (list), >= -1: layer points whose probes reach another wall (crevice or ridge of a
                                         ! few cells: a probe nearer to another part of the surface, or solid points with normal n_q.n <
                                         ! rgh_pcos in a probe stencil) are forced to zero velocity instead of the continuation; the
                                         ! number of such points is printed (0.5 is a reasonable value); < -1: off
  real(dp) :: rgh_kw = -1d0         ! smooth 4: < 0 fit through zero at the wall; >= 0 fit through the wall velocity f0, target shifted by -rgh_kw*f0
                                         ! part of the error inside the layer (rgh_nfree sets both to 0)
  logical  :: rgh_nfree = .false.        ! .true.: inside the layer only the tangential velocity is forced; the
                                         ! normal velocity follows from continuity (the target is then reachable)
  real(dp), allocatable :: ywall(:)      ! distance from the lower wall, 1+eta
  real(dp), allocatable :: rgh_h(:,:)    ! (nxp,nzp) roughness height above the wall
  ! ---- parametric forcing approach for modelled roughness (namelist &pfa_nml) ----
  ! Busse & Sandham (2012), Forooghi et al. (2018), Schaefer et al. (2022):
  !   F_x = -(A + B |u|) u,  F_z = -(A + B |w|) w,  F_y = 0
  ! with A, B functions of the height d above a reference level y0(x,z) and a
  ! weight w(x,z) (0 outside the rough patches).  With rough_mode = 2 the force
  ! acts in the fluid (phi > 0) only, so a patch can lie below the surrounding
  ! immersed wall (recessed roughness): y0 is then the floor of the recess.
  logical  :: pfa = .false.
  character(len=256) :: pfa_file = 'pfa.bin'
  real(dp) :: pfa_fa = 1d0, pfa_fb = 1d0 ! factors on A and B of the file (retuning of k_K and c_D)
  real(dp) :: pfa_amax = 0d0             ! > 0: upper bound of A (after pfa_fa)
  logical  :: pfa_upper = .false.        ! also below the upper wall (mirror image)
  logical  :: pfa_v = .false.            ! .true.: force the wall-normal velocity as well (blaq loctyp 11 of 2017)
  logical  :: pfa_vmag = .false.         ! v forcing: quadratic part B |u_vec| v instead of B |v| v
  real(dp) :: pfa_fv = 1d0               ! factor on the v forcing
  real(dp) :: pfa_hs = 0d0               ! > 0: solid block of this height above the wall where the weight w < 1:
  real(dp) :: pfa_as = 0d0               !      force -(1-w) pfa_as u_i on all components (smooth patch next to roughness)
  integer  :: pfa_nt = 2
  real(dp) :: pfa_dmax = 0d0, pfa_rdt = 0d0
  real(dp), allocatable :: pfa_a(:), pfa_b(:), pfa_y0(:,:), pfa_w(:,:)

  ! slip length at both walls (namelist flow): u = slip_len du/dn, w = slip_len dw/dn, v = 0 (n into the fluid);
  ! implicit, every Fourier mode; uses the general loop of linear_step.  Not with cflux or ibc /= 0.
  real(dp) :: slip_len = 0d0

  ! ---- statistics (namelist &stats) ------------------------------------
  integer  :: ixys = 0                   ! sample every ixys full steps (0: off)
  logical  :: stat_mask = .true.         ! rough_mode 2: statistics over the fluid points only (see README)
  real(dp) :: txys = 0d0                 ! start time for statistics
  character(len=256) :: stat_file = 'stat.dat'
  character(len=256) :: hist_file = 'history.dat'
  logical  :: mean3d = .false.           ! time average of the velocity field (all Fourier modes) at the statistics samples,
  character(len=256) :: mean_file = 'mean.u'   ! written as a velocity file (for flows that are not homogeneous in x, z)

  ! ---- state of the run --------------------------------------------------
  real(dp) :: re, xl, zl, t, dstar
  integer  :: fltype
  real(dp) :: px, mflux
  real(dp) :: u0low=0, u0upp=0, w0low=0, w0upp=0, du0upp=0

  ! ---- grid ---------------------------------------------------------------
  real(dp), allocatable :: alfa(:), beta(:), eta(:), deta(:), wint(:)
  real(dp), allocatable :: dyi(:)        ! inverse y spacing used in CFL

  ! profiling (prof = .true. in namelist run): wall time per section, with a device synchronisation at
  ! every timer call (this slows the run down a little, so it is off by default)
  logical  :: prof = .false.
  integer, parameter :: nprof = 16
  real(dp) :: tprof(nprof) = 0d0
  integer(8) :: pc_last = 0, pc_rate = 1
  character(len=28) :: prof_name(nprof) = [character(len=28) :: &
       'nonlin: copies for 2D FFT', 'nonlin: 2D FFT backward', 'nonlin: 2D FFT forward', &
       'nonlin: products, CFL, stats', 'nonlin: velocity forcing', 'nonlin: scalar products', &
       'nonlin: scalar forcing', 'linear: Chebyshev forward', 'linear: Chebyshev backward', &
       'linear: mode kernel 1 (rhs)', 'linear: mode kernel 2 (solve)', 'linear: mean mode (host)', &
       'linear: other', 'other', ' ', ' ']
  interface
     function cudaDeviceSynchronize() bind(C, name='cudaDeviceSynchronize') result(ierr)
       use iso_c_binding, only: c_int
       integer(c_int) :: ierr
     end function cudaDeviceSynchronize
  end interface
  namelist /run/ init_file, end_file, tmax, maxit, wallmax, dt, nst, cflmaxin, icfl, ilog, &
                 tsave_int, gpu_id, nx, ny, nz, nyb, nzb, debug_level, prof
  namelist /flow/ cflux, retau, mflux_in, rot, ibc, re_in, slip_len
  namelist /scalar/ nsc, pr, theta_low, theta_upp, source_u, source_c, tbc, slab_l, slab_t, cht_delta, cht_neu, cht, ncht, cht_k, cht_c, cht_qs, cht_gain, cht_gain_i, cht_xsrc
  namelist /stats/ ixys, txys, stat_file, hist_file, stat_mask, mean3d, mean_file
  namelist /pfa_nml/ pfa, pfa_file, pfa_fa, pfa_fb, pfa_amax, pfa_upper, pfa_v, pfa_vmag, pfa_fv, pfa_hs, pfa_as
  namelist /rough_nml/ rough, rough_file, rgh_ampl2, upper_wall, rough_mode, rgh_delta, rgh_smooth, rgh_ampl_in, sdf_file, rgh_tau, rgh_np, rgh_hp, rgh_cut, rgh_ext, rgh_nfree, rgh_ff, rgh_gn, rgh_gni, rgh_kw, rgh_th2, rgh_lnorm, rgh_list, rgh_adv, rgh_pcos

contains

  !---------------------------------------------------------------------
  ! profiling: ptic starts a section, ptoc(id) adds the time since the last
  ! ptic/ptoc to section id and starts the next one
  !---------------------------------------------------------------------
  subroutine ptic()
    integer :: ierr
    if (.not. prof) return
    ierr = cudaDeviceSynchronize()
    call system_clock(pc_last, pc_rate)
  end subroutine ptic

  subroutine ptoc(id)
    integer, intent(in) :: id
    integer :: ierr
    integer(8) :: c
    if (.not. prof) return
    ierr = cudaDeviceSynchronize()
    call system_clock(c)
    tprof(id) = tprof(id) + real(c - pc_last, dp)/real(pc_rate, dp)
    pc_last = c
  end subroutine ptoc

  subroutine prof_report(nsteps)
    integer, intent(in) :: nsteps
    integer :: i
    if (.not. prof) return
    write(*,'(a)') ' Profile (seconds per time step, share of the sum):'
    do i = 1, nprof
       if (tprof(i) > 0d0) write(*,'(3x,a28,f10.5,f7.1,a)') prof_name(i), tprof(i)/max(nsteps,1), 100d0*tprof(i)/sum(tprof), ' %'
    end do
    write(*,'(3x,a28,f10.5)') 'sum', sum(tprof)/max(nsteps,1)
  end subroutine prof_report

  subroutine read_input(fname)
    character(len=*), intent(in) :: fname
    integer :: iu10, ios
    open(newunit=iu10, file=fname, status='old', action='read', iostat=ios)
    if (ios /= 0) then
       write(*,*) 'Cannot open input file ', trim(fname); stop 1
    end if
    read(iu10, nml=run, iostat=ios);    if (ios > 0) stop 'error in namelist &run'
    rewind(iu10)
    read(iu10, nml=flow, iostat=ios);   if (ios > 0) stop 'error in namelist &flow'
    rewind(iu10)
    read(iu10, nml=scalar, iostat=ios); if (ios > 0) stop 'error in namelist &scalar'
    rewind(iu10)
    read(iu10, nml=stats, iostat=ios);  if (ios > 0) stop 'error in namelist &stats'
    rewind(iu10)
    read(iu10, nml=rough_nml, iostat=ios); if (ios > 0) stop 'error in namelist &rough_nml'
    rewind(iu10)
    read(iu10, nml=pfa_nml, iostat=ios); if (ios > 0) stop 'error in namelist &pfa_nml'
    close(iu10)
    if (nst /= 3 .and. nst /= 4) stop 'nst must be 3 or 4'
    if (nsc < 0 .or. nsc > mxsc) stop 'nsc out of range'
    if (ncht < 0) stop 'ncht < 0'
    if (cht .and. ncht == 0) ncht = 1
    cht = ncht > 0
    if (2*ncht > nsc) stop 'cht needs nsc >= 2*ncht (scalars 2m-1, 2m: fluid and solid temperature of pair m)'
    if (cht) then
       if (any(cht_k(1:ncht) <= 0d0) .or. any(cht_c(1:ncht) <= 0d0)) stop 'cht_k and cht_c must be positive'
    end if
    if (any(tbc(1:max(nsc,1)) > 4)) stop 'tbc must be -1 (automatic), 0, 1, 2, 3 or 4'
    if (any(tbc(1:max(nsc,1)) == 4 .and. slab_l(1:max(nsc,1)) <= 0d0)) stop 'tbc = 4 needs slab_l > 0'
    if (cht_neu < 0 .or. cht_neu > 1) stop 'cht_neu must be 0 or 1'
    if (ibc /= 0 .and. ibc /= 4) stop 'only ibc=0 and ibc=4 implemented'
  end subroutine read_input

  !---------------------------------------------------------------------
  ! Sizes, wavenumbers and grid (blaq: preprbl.f, boxcfl.f)
  !---------------------------------------------------------------------
  subroutine setup_grid()
    integer :: x, y, z, i
    real(dp) :: dyinv
    if (mod(nx,2) /= 0 .or. mod(nz,2) /= 0) stop 'nx and nz must be even'
    if (mod(ny,2) /= 1) stop 'ny must be odd'
    if (ny < 9) stop 'ny too small'
    nkx = nx/2
    nxp = nx + nx/2
    nzp = nz + nz/2
    nxh = nxp/2 + 1
    if (nyb <= 0 .or. nyb > ny) nyb = ny
    if (nzb <= 0 .or. nzb > nz) nzb = nz
    allocate(alfa(nkx), beta(nz), eta(ny), deta(ny), wint(ny), dyi(ny))
    do x = 1, nkx
       alfa(x) = 2d0*pi/xl*real(x-1,dp)
    end do
    beta(1) = 0d0
    do z = 2, nz/2+1
       beta(z)      =  2d0*pi/zl*real(z-1,dp)
       beta(nz+2-z) = -2d0*pi/zl*real(z-1,dp)
    end do
    do y = 1, ny
       eta(y) = cos(pi*real(y-1,dp)/real(ny-1,dp))
    end do
    deta(1)  = 1d0 - eta(2)
    deta(ny) = deta(1)
    do y = 2, ny-1
       deta(y) = (eta(y-1)-eta(y+1))*0.5d0
    end do
    ! integration weights (Clenshaw-Curtis), as in preprbl.f
    do y = 1, ny
       wint(y) = -0.5d0
       do i = 1, (ny+1)/2-2
          wint(y) = wint(y) + cos(pi*real(2*i*(y-1),dp)/real(ny-1,dp))/real((2*i)**2-1,dp)
       end do
       wint(y) = wint(y) + 0.5d0*cos(pi*real(y-1,dp))/real((ny-1)**2-1,dp)
       wint(y) = -4d0/real(ny-1,dp)*wint(y)
       if (y == 1 .or. y == ny) wint(y) = wint(y)*0.5d0
    end do
    ! inverse y spacing for the CFL estimate (boxcfl.f; note blaq uses 3.14)
    do y = 1, ny
       dyinv = 1d0/deta(y)
       if (ny >= 17) then
          if (nsc == 0) then
             dyinv = min(dyinv, real(ny-1,dp)**2/10d0/3.14d0)
          else
             dyinv = min(dyinv, real(ny-1,dp)**2/10d0/3.14d0*6d0)
          end if
       end if
       dyi(y) = dyinv
    end do
  end subroutine setup_grid

  !---------------------------------------------------------------------
  ! Roughness height map, format of blaq's rgh_h.bin (raw binary):
  !   int32 nxp, int32 nzp, int32 rgh_maxyn, real64 rgh_ampl,
  !   real64 rgh_h(nxp,nzp)   on the dealiased physical grid
  !---------------------------------------------------------------------
  subroutine read_roughness()
    integer :: iu13, ios
    integer(4) :: nxr, nzr, myn
    allocate(rgh_h(nxp,nzp), ywall(ny))
    rgh_h = 0d0
    ywall = 1d0 + eta
    if (rough .and. rough_mode == 2) then
       call read_sdf()
       return
    end if
    allocate(sdf(1,1,1), snx(1,1,1), sny(1,1,1), snz(1,1,1))
    sdf = 1d0; snx = 0d0; sny = 0d0; snz = 0d0
    if (.not. rough) return
    open(newunit=iu13, file=rough_file, form='unformatted', access='stream', status='old', iostat=ios)
    if (ios /= 0) then
       write(*,*) 'Cannot open roughness file ', trim(rough_file); stop 1
    end if
    read(iu13) nxr, nzr, myn, rgh_ampl
    if (nxr /= nxp .or. nzr /= nzp) then
       write(*,*) 'Roughness file is ', nxr, ' x ', nzr, ' but the dealiased grid is ', nxp, ' x ', nzp
       stop 1
    end if
    rgh_maxyn = myn
    if (rgh_ampl_in > 0d0) rgh_ampl = rgh_ampl_in
    read(iu13) rgh_h
    close(iu13)
    write(*,'(a,a)')      ' Roughness file       : ', trim(rough_file)
    write(*,'(a,i5,a,f10.3,a,f10.3)') '   rgh_maxyn =', rgh_maxyn, '  rgh_ampl =', rgh_ampl, '  rgh_ampl2 =', rgh_ampl2
    write(*,'(a,f10.6,a,f10.6,a,l2)') '   height min/max =', minval(rgh_h), ' /', maxval(rgh_h), '   upper wall:', upper_wall
    if (2*rgh_maxyn+2 > ny) stop 'rgh_maxyn too large'
    if (rough_mode == 1) then
       write(*,'(a,f9.5,a,i2)') '   mirror forcing (Mohd-Yusof): layer thickness =', rgh_delta, '  smoothing type', rgh_smooth
       if (nyb /= ny) stop 'rough_mode = 1 needs nyb = ny (all planes in one slab)'
    end if
  end subroutine read_roughness

  !---------------------------------------------------------------------
  ! Parametric forcing.  File (raw binary):
  !   int32 nxp, int32 nzp, int32 nt, real64 dmax,
  !   real64 A(nt), B(nt)        at the heights d = (i-1)*dmax/(nt-1) above y0
  !                              (A in 1/time, B in 1/length, code units)
  !   real64 y0(nxp,nzp)         reference level (distance from the lower wall)
  !   real64 w(nxp,nzp)          weight of the force, 0 ... 1
  ! on the dealiased physical grid, x fastest.
  !---------------------------------------------------------------------
  subroutine read_pfa()
    integer :: iu14, ios, nxr, nzr, nt
    if (.not. pfa) then
       allocate(pfa_a(2), pfa_b(2), pfa_y0(1,1), pfa_w(1,1))
       pfa_a = 0d0; pfa_b = 0d0; pfa_y0 = 0d0; pfa_w = 0d0
       return
    end if
    open(newunit=iu14, file=pfa_file, form='unformatted', access='stream', status='old', iostat=ios)
    if (ios /= 0) then
       write(*,*) 'Cannot open parametric-forcing file ', trim(pfa_file); stop 1
    end if
    read(iu14) nxr, nzr, nt, pfa_dmax
    if (nxr /= nxp .or. nzr /= nzp) then
       write(*,*) 'pfa file: grid', nxr, nzr, ' expected', nxp, nzp; stop 1
    end if
    if (nt < 2 .or. pfa_dmax <= 0d0) stop 'pfa file: nt < 2 or dmax <= 0'
    pfa_nt = nt
    allocate(pfa_a(nt), pfa_b(nt), pfa_y0(nxp,nzp), pfa_w(nxp,nzp))
    read(iu14) pfa_a, pfa_b, pfa_y0, pfa_w
    close(iu14)
    pfa_a = pfa_fa*pfa_a; pfa_b = pfa_fb*pfa_b
    if (pfa_amax > 0d0) pfa_a = min(pfa_a, pfa_amax)
    pfa_rdt = real(nt-1,dp)/pfa_dmax
    write(*,'(a,a)')      ' Parametric forcing   : ', trim(pfa_file)
    write(*,'(a,i6,a,f9.5,a,es11.4,a,es11.4,a,l2)') '   table points', nt, '  height', pfa_dmax, '  max A =', maxval(pfa_a), &
         '  max B =', maxval(pfa_b), '   upper wall:', pfa_upper
    write(*,'(a,f8.4,a,f9.5,a,f9.5)') '   forced fraction of the plan area =', sum(pfa_w)/real(nxp*nzp,dp), &
         '   reference level min/max =', minval(pfa_y0), ' /', maxval(pfa_y0)
  end subroutine read_pfa

  !---------------------------------------------------------------------
  ! Signed distance function for rough_mode = 2.  File (raw binary):
  !   int32 nxp, int32 nzp, int32 ny,
  !   real64 phi(nxp,nzp,ny)   x fastest, then z, then y
  ! on the points x_i = (i-1)*xl/nxp, z_k = (k-1)*zl/nzp, and the wall
  ! distance y_j = 1 + cos(pi*(j-1)/(ny-1)) (j = 1 is the upper wall).
  ! phi > 0 in the fluid, <= 0 in the solid.  The unit normals (pointing
  ! into the fluid) are computed here by central differences.
  !---------------------------------------------------------------------
  subroutine read_sdf()
    integer :: iu14, ios, i, j, k, ip, im, kp, km, jp, jm
    integer(4) :: n1, n2, n3
    real(dp) :: gx, gy, gz, gn, dxp, dzp
    open(newunit=iu14, file=sdf_file, form='unformatted', access='stream', status='old', iostat=ios)
    if (ios /= 0) then
       write(*,*) 'Cannot open signed-distance file ', trim(sdf_file); stop 1
    end if
    read(iu14) n1, n2, n3
    if (n1 /= nxp .or. n2 /= nzp .or. n3 /= ny) then
       write(*,*) 'Signed-distance file is ', n1, n2, n3, ' but the grid is ', nxp, nzp, ny; stop 1
    end if
    allocate(sdf(nxp,nzp,ny), snx(nxp,nzp,ny), sny(nxp,nzp,ny), snz(nxp,nzp,ny))
    read(iu14) sdf
    close(iu14)
    if (nyb /= ny) stop 'rough_mode = 2 needs nyb = ny (all planes in one slab)'
    rgh_ampl = 100d0
    if (rgh_ampl_in > 0d0) rgh_ampl = rgh_ampl_in
    dxp = xl/real(nxp,dp); dzp = zl/real(nzp,dp)
    do j = 1, ny
       jm = max(j-1,1); jp = min(j+1,ny)
       do k = 1, nzp
          km = modulo(k-2,nzp)+1; kp = modulo(k,nzp)+1
          do i = 1, nxp
             im = modulo(i-2,nxp)+1; ip = modulo(i,nxp)+1
             gx = (sdf(ip,k,j) - sdf(im,k,j))/(2d0*dxp)
             gz = (sdf(i,kp,j) - sdf(i,km,j))/(2d0*dzp)
             gy = (sdf(i,k,jp) - sdf(i,k,jm))/(ywall(jp) - ywall(jm))
             gn = sqrt(gx*gx + gy*gy + gz*gz)
             if (gn < 1d-12) then
                gx = 0d0; gy = 0d0; gz = 0d0; gn = 1d0
             end if
             snx(i,k,j) = gx/gn; sny(i,k,j) = gy/gn; snz(i,k,j) = gz/gn
          end do
       end do
    end do
    write(*,'(a,a)') ' Signed-distance file : ', trim(sdf_file)
    write(*,'(a,f10.5,a,f10.5,a,f8.4)') '   phi min/max =', minval(sdf), ' /', maxval(sdf), &
         '   solid fraction of grid points =', real(count(sdf <= 0d0),dp)/real(size(sdf),dp)
    write(*,'(a,f9.5,a,i2,a,f9.3,a,f9.3)') '   mirror forcing: layer thickness =', rgh_delta, '  smoothing type', rgh_smooth, &
         '  gains', 0.5d0*rgh_ampl, ' /', rgh_ampl2
  end subroutine read_sdf

end module mod_par
