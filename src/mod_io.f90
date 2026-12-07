!***********************************************************************
! mod_io : reading and writing of SIMSON velocity files (*.u), in the
!          format of blaq's rdiscbl.f / wdiscbl.f (Fortran sequential
!          unformatted, native byte order):
!
!   rec 1 : re, pou(logical), xl, zl, t, xs [, (pr(i), m1(i), i=1,nscalar)]
!   rec 2 : nx, nyp, nzc, nfzsym
!   rec 3 : fltype, dstar
!   then for each field (u, v, w, scalars), for z=1..nz, for y=1..nyp:
!           one record with nx reals = (real,imag) of the nx/2 x-modes
!   y=1 is the upper wall.
!
! On input the field may have a different resolution than the run: it is
! then truncated/padded in Fourier space (x,z) and re-interpolated
! spectrally (Chebyshev) in y.
!***********************************************************************
module mod_io
  use mod_par
  use mod_solver
  implicit none
  integer :: nxf, nyf, nzf, nscf
contains

  !---------------------------------------------------------------------
  ! Read only the header (to get resolution, box, Reynolds number, time)
  !---------------------------------------------------------------------
  subroutine read_header(fname)
    character(len=*), intent(in) :: fname
    integer :: iu11, ios, reclen, nfzsym
    integer(4) :: m4
    logical(4) :: pou
    real(dp) :: xs, prf(mxsc), m1f(mxsc)
    integer :: i
    open(newunit=iu11, file=fname, form='unformatted', access='stream', status='old', iostat=ios)
    if (ios /= 0) then
       write(*,*) 'Cannot open field file ', trim(fname); stop 1
    end if
    read(iu11) m4
    reclen = m4
    nscf = (reclen - 44)/16
    if (nscf < 0 .or. nscf > mxsc .or. 44+16*nscf /= reclen) then
       write(*,*) 'Unexpected header record length ', reclen, ' (wrong byte order?)'; stop 1
    end if
    read(iu11) re, pou, xl, zl, t, xs, (prf(i), m1f(i), i=1,nscf)
    read(iu11) m4
    read(iu11) m4
    read(iu11) nxf, nyf, nzf, nfzsym
    read(iu11) m4
    read(iu11) m4
    read(iu11) fltype, dstar
    close(iu11)
    if (nfzsym /= 0) stop 'files with z-symmetry are not supported'
    if (fltype /= 1) then
       write(*,*) 'fltype = ', fltype, ' : only temporal channel flow (fltype 1) is supported'; stop 1
    end if
    if (abs(dstar-1d0) > 1d-12) stop 'dstar /= 1 not supported'
    write(*,'(a,a)')        ' Initial field        : ', trim(fname)
    write(*,'(a,3i6,a,i2)') '   nx,ny,nz in file   : ', nxf, nyf, nzf, '   scalars: ', nscf
    write(*,'(a,f14.6,a,f12.6,a,f12.6,a,f14.6)') '   Re =', re, '  xl =', xl, '  zl =', zl, '  t =', t
    do i = 1, min(nscf, nsc)
       pr(i) = prf(i)
       write(*,'(a,i2,a,f10.5)') '   Prandtl number of scalar ', i, ' (from file): ', pr(i)
    end do
  end subroutine read_header

  !---------------------------------------------------------------------
  ! Read the fields into u (and th), resampling if necessary.
  ! Host arrays only; the caller updates the device.
  !---------------------------------------------------------------------
  subroutine read_field(fname)
    character(len=*), intent(in) :: fname
    complex(dp), allocatable :: uf(:,:,:), ug(:,:,:), row(:)
    real(dp), allocatable :: pmat(:,:)
    integer :: iu11, i, x, y, z, nkxf, nfld, m, zz, zf, kc, k, j, jf
    integer(4) :: m4
    real(dp) :: ck, s, thj, thk
    complex(dp) :: csum
    logical :: same

    nkxf = nxf/2
    nfld = 3 + min(nsc, nscf)
    same = (nxf == nx .and. nyf == ny .and. nzf == nz)
    allocate(uf(nkxf,nzf,nyf), row(nkxf))
    if (.not. same) then
       allocate(ug(nkx,nz,nyf))
       write(*,'(a,3i6,a,3i6)') '   resampling field from ', nxf, nyf, nzf, ' to ', nx, ny, nz
       ! interpolation matrix in y: Chebyshev analysis on the file grid,
       ! truncation to the common coefficients, synthesis on the run grid
       allocate(pmat(ny,nyf))
       kc = min(ny, nyf)
       pmat = 0d0
       do jf = 1, nyf
          do j = 1, ny
             s = 0d0
             do k = 1, kc
                ck = 1d0; if (k == 1 .or. k == nyf) ck = 2d0
                thk = pi*real(k-1,dp)*real(jf-1,dp)/real(nyf-1,dp)
                thj = pi*real(k-1,dp)*real(j-1,dp)/real(ny-1,dp)
                s = s + 2d0/(real(nyf-1,dp)*ck)*cos(thk)*cos(thj)
             end do
             if (jf == 1 .or. jf == nyf) s = 0.5d0*s
             pmat(j,jf) = s
          end do
       end do
    end if

    open(newunit=iu11, file=fname, form='unformatted', access='stream', status='old')
    ! skip the three header records
    do i = 1, 3
       read(iu11) m4
       call skip_bytes(iu11, int(m4))
       read(iu11) m4
    end do
    do i = 1, nfld
       do z = 1, nzf
          do y = 1, nyf
             read(iu11) m4
             read(iu11) row
             read(iu11) m4
             uf(:,z,y) = row
          end do
       end do
       if (same) then
          if (i <= 3) then
             u(:,:,:,i) = uf
          else
             th(:,:,:,i-3) = uf
          end if
       else
          ! Fourier truncation / padding in x and z (oddball dropped)
          ug = 0d0
          do m = 1, min(nz/2, nzf/2)                 ! kz = 0 ..
             ug(1:min(nkx,nkxf),m,:) = uf(1:min(nkx,nkxf),m,:)
          end do
          do m = 1, min(nz/2, nzf/2) - 1             ! kz = -1, -2, ...
             zz = nz + 1 - m; zf = nzf + 1 - m
             ug(1:min(nkx,nkxf),zz,:) = uf(1:min(nkx,nkxf),zf,:)
          end do
          ! Chebyshev interpolation in y
          if (nyf == ny) then
             if (i <= 3) then
                u(:,:,:,i) = ug
             else
                th(:,:,:,i-3) = ug
             end if
          else
             ! plane by plane (contiguous in memory; the mode-by-mode order took hours on large grids)
             !$omp parallel do private(j, jf, z, x)
             do j = 1, ny
                if (i <= 3) then
                   u(:,:,j,i) = 0d0
                else
                   th(:,:,j,i-3) = 0d0
                end if
                do jf = 1, nyf
                   if (pmat(j,jf) == 0d0) cycle
                   do z = 1, nz
                      do x = 1, nkx
                         if (i <= 3) then
                            u(x,z,j,i) = u(x,z,j,i) + pmat(j,jf)*ug(x,z,jf)
                         else
                            th(x,z,j,i-3) = th(x,z,j,i-3) + pmat(j,jf)*ug(x,z,jf)
                         end if
                      end do
                   end do
                end do
             end do
          end if
       end if
    end do
    close(iu11)

    ! scalars that are not in the file: linear conduction profile
    do i = min(nsc,nscf)+1, nsc
       th(:,:,:,i) = 0d0
       do y = 1, ny
          th(1,1,y,i) = 0.5d0*(theta_upp(i)+theta_low(i)) + 0.5d0*(theta_upp(i)-theta_low(i))*eta(y)
       end do
       write(*,'(a,i2,a)') '   scalar ', i, ' not in file: initialised with the conduction profile'
    end do
    ! oddball mode is not used
    u(:,nz/2+1,:,:) = 0d0
    if (nsc > 0) th(:,nz/2+1,:,:) = 0d0

    ! wall velocities from the mean mode (rdiscbl.f)
    u0upp = real(u(1,1,1,1),dp);  u0low = real(u(1,1,ny,1),dp)
    w0upp = real(u(1,1,1,3),dp);  w0low = real(u(1,1,ny,3),dp)
    if (abs(u0low) < 1d-8) u0low = 0d0
    if (abs(w0low) < 1d-8) w0low = 0d0
    if (abs(u0upp) < 1d-8) u0upp = 0d0
    if (abs(w0upp) < 1d-8) w0upp = 0d0
    du0upp = 0d0
    deallocate(uf, row)
  end subroutine read_field

  subroutine skip_bytes(iu11, n)
    integer, intent(in) :: iu11, n
    character(len=1) :: c(n)
    read(iu11) c
  end subroutine skip_bytes

  !---------------------------------------------------------------------
  ! Write the velocities (and scalars) in SIMSON format.
  ! The host copies of u and th must be up to date.
  !---------------------------------------------------------------------
  subroutine write_field(fname)
    character(len=*), intent(in) :: fname
    integer :: iu11, i, y, z
    integer(4) :: m4
    logical(4) :: pou
    complex(dp), allocatable :: row(:)
    allocate(row(nkx))
    pou = .false.
    open(newunit=iu11, file=fname, form='unformatted', access='stream', status='replace')
    m4 = 44 + 16*nsc
    write(iu11) m4
    write(iu11) re, pou, xl, zl, t, 0d0, (pr(i), 0d0, i=1,nsc)
    write(iu11) m4
    m4 = 16
    write(iu11) m4, nx, ny, nz, 0, m4
    m4 = 12
    write(iu11) m4, fltype, dstar, m4
    m4 = 8*nx
    do i = 1, 3+nsc
       do z = 1, nz
          do y = 1, ny
             if (i <= 3) then
                row = u(:,z,y,i)
             else
                row = th(:,z,y,i-3)
             end if
             write(iu11) m4, row, m4
          end do
       end do
    end do
    close(iu11)
    deallocate(row)
  end subroutine write_field

  !---------------------------------------------------------------------
  ! mean3d: write the time-averaged velocity field in SIMSON format
  !---------------------------------------------------------------------
  subroutine write_mean(fname)
    character(len=*), intent(in) :: fname
    integer :: iu11, i, y, z
    integer(4) :: m4
    logical(4) :: pou
    complex(dp), allocatable :: row(:)
    if (.not. mean3d .or. mean_n <= 0d0) return
    allocate(row(nkx))
    pou = .false.
    open(newunit=iu11, file=fname, form='unformatted', access='stream', status='replace')
    m4 = 44
    write(iu11) m4
    write(iu11) re, pou, xl, zl, stat_t1, 0d0
    write(iu11) m4
    m4 = 16
    write(iu11) m4, nx, ny, nz, 0, m4
    m4 = 12
    write(iu11) m4, fltype, dstar, m4
    m4 = 8*nx
    do i = 1, 3
       call mean_phys(i)
       do z = 1, nz
          do y = 1, ny
             row = umean(:,z,y,4)/mean_n
             write(iu11) m4, row, m4
          end do
       end do
    end do
    close(iu11)
    deallocate(row)
  end subroutine write_mean

  !---------------------------------------------------------------------
  ! Write the accumulated statistics (plane and time averages)
  !---------------------------------------------------------------------
  subroutine write_stats(fname)
    character(len=*), intent(in) :: fname
    integer :: iu12, y, k
    real(dp) :: s(nstat), utau_l, utau_u
    if (stat_n <= 0d0) return
    !$acc update host(stat)
    open(newunit=iu12, file=fname, status='replace')
    write(iu12,'(a)') '# simson_gpu statistics: averages over x, z and time'
    write(iu12,'(a,f14.6,a,f14.6,a,i10)') '# t = ', stat_t0, ' ... ', stat_t1, '   samples: ', int(stat_n)
    write(iu12,'(a,es16.8,a,es18.10,a,f10.5,a,f10.5)') '# Re = ', re, '  px = ', px, '  xl = ', xl, '  zl = ', zl
    write(iu12,'(a)') '# uu, vv, ... are second moments <u u>, NOT fluctuations; y = 1+eta (0: lower wall, 2: upper wall)'
    write(iu12,'(a,a16,*(a17))') '#', 'y', (trim(stat_name(k)), k=1,nstat)
    do y = ny, 1, -1
       s = stat(y,:)/stat_n
       write(iu12,'(*(es17.9))') 1d0+eta(y), s
    end do
    close(iu12)
  end subroutine write_stats

end module mod_io
