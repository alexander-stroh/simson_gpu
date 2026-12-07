!***********************************************************************
! mod_fft : cuFFT plans and transforms
!
!  - 2D Fourier transforms of batches of xz-planes
!      spectral cb(nxh,nzp,nyb)  <->  physical rb(nxp,nzp,nyb)
!    both unnormalised, exactly as blaq's vrfftb/vcfftb and
!    vrfftf/vcfftf (so a forward+backward pair multiplies by nxp*nzp).
!  - Chebyshev transforms in y (DCT-I) of batches of columns
!      f(nkx,nzb,ny), done as a complex FFT of length 2(ny-1) on the
!      even extension (strided along the last index of the work array).
!***********************************************************************
module mod_fft
  use mod_par
  use cufft
  use openacc
  implicit none
  integer :: plan_b2d, plan_f2d, plan_dct, plan_dcs
  integer :: nn2                               ! 2*(ny-1)
  complex(dp), allocatable :: wdct(:,:,:)      ! (nkx,nzb,nn2)
  complex(4), allocatable :: wdcs(:,:,:)       ! the same in single precision (SPNL)
contains

  subroutine fft_init()
    integer :: ierr
    nn2 = 2*(ny-1)
#ifdef SPNL
    ierr = cufftPlanMany(plan_b2d, 2, [nzp,nxp], [nzp,nxh], 1, nxh*nzp, &
                         [nzp,nxp], 1, nxp*nzp, CUFFT_C2R, nyb)
    if (ierr /= 0) stop 'cufftPlanMany C2R failed'
    ierr = cufftPlanMany(plan_f2d, 2, [nzp,nxp], [nzp,nxp], 1, nxp*nzp, &
                         [nzp,nxh], 1, nxh*nzp, CUFFT_R2C, nyb)
    if (ierr /= 0) stop 'cufftPlanMany R2C failed'
    ierr = cufftPlanMany(plan_dcs, 1, [nn2], [nn2], nkx*nzb, 1, [nn2], nkx*nzb, 1, CUFFT_C2C, nkx*nzb)
    if (ierr /= 0) stop 'cufftPlanMany C2C failed'
    allocate(wdcs(nkx,nzb,nn2))
    !$acc enter data create(wdcs)
#else
    ierr = cufftPlanMany(plan_b2d, 2, [nzp,nxp], [nzp,nxh], 1, nxh*nzp, &
                         [nzp,nxp], 1, nxp*nzp, CUFFT_Z2D, nyb)
    if (ierr /= 0) stop 'cufftPlanMany Z2D failed'
    ierr = cufftPlanMany(plan_f2d, 2, [nzp,nxp], [nzp,nxp], 1, nxp*nzp, &
                         [nzp,nxh], 1, nxh*nzp, CUFFT_D2Z, nyb)
    if (ierr /= 0) stop 'cufftPlanMany D2Z failed'
#endif
    ! columns along the last index of the work array (stride nkx*nzb): the copies in
    ! and out then keep the layout of the fields and are contiguous
    ierr = cufftPlanMany(plan_dct, 1, [nn2], [nn2], nkx*nzb, 1, [nn2], nkx*nzb, 1, CUFFT_Z2Z, nkx*nzb)
    if (ierr /= 0) stop 'cufftPlanMany Z2Z failed'
    allocate(wdct(nkx,nzb,nn2))
    !$acc enter data create(wdct)
  end subroutine fft_init

  !---------------------------------------------------------------------
  ! spectral -> physical, batch of nyb planes (unnormalised)
  !---------------------------------------------------------------------
  subroutine fft_b2d(cb, rb)
    complex(rp), intent(inout) :: cb(nxh,nzp,nyb)
    real(rp), intent(inout) :: rb(nxp,nzp,nyb)
    integer :: ierr
    !$acc host_data use_device(cb, rb)
#ifdef SPNL
    ierr = cufftExecC2R(plan_b2d, cb, rb)
#else
    ierr = cufftExecZ2D(plan_b2d, cb, rb)
#endif
    !$acc end host_data
    if (ierr /= 0) stop 'cufftExec (spectral -> physical) failed'
    call ptoc(2)
  end subroutine fft_b2d

  !---------------------------------------------------------------------
  ! physical -> spectral, batch of nyb planes (unnormalised)
  !---------------------------------------------------------------------
  subroutine fft_f2d(rb, cb)
    real(rp), intent(inout) :: rb(nxp,nzp,nyb)
    complex(rp), intent(inout) :: cb(nxh,nzp,nyb)
    integer :: ierr
    !$acc host_data use_device(rb, cb)
#ifdef SPNL
    ierr = cufftExecR2C(plan_f2d, rb, cb)
#else
    ierr = cufftExecD2Z(plan_f2d, rb, cb)
#endif
    !$acc end host_data
    if (ierr /= 0) stop 'cufftExec (physical -> spectral) failed'
    call ptoc(3)
  end subroutine fft_f2d

  !---------------------------------------------------------------------
  ! Chebyshev forward transform of the z-slab z0+1..z0+nzl of a main
  ! array: values on the Gauss-Lobatto points -> Chebyshev coefficients,
  ! multiplied by scale:
  !   a_k = scale * 2/(N c_k) * sum'' f_j cos(pi j k/N)
  ! lsp: in single precision (only in the SPNL build, for quantities that
  ! enter the nonlinear term only).
  !---------------------------------------------------------------------
  subroutine dct_fwd(nzl, z0, fin, fout, scale, lsp)
    integer, intent(in) :: nzl, z0
    complex(dp), intent(in)  :: fin(nkx,nz,ny)
    complex(dp), intent(out) :: fout(nkx,nzb,ny)
    real(dp), intent(in) :: scale
    logical, intent(in) :: lsp
    integer :: x, z, j, ierr
    real(dp) :: s
    s = scale/real(ny-1,dp)
#ifdef SPNL
    if (lsp) then
       !$acc parallel loop collapse(3) present(fin, wdcs)
       do j = 1, nn2
          do z = 1, nzl
             do x = 1, nkx
                if (j <= ny) then
                   wdcs(x,z,j) = fin(x,z0+z,j)
                else
                   wdcs(x,z,j) = fin(x,z0+z,nn2+2-j)
                end if
             end do
          end do
       end do
       !$acc host_data use_device(wdcs)
       ierr = cufftExecC2C(plan_dcs, wdcs, wdcs, CUFFT_FORWARD)
       !$acc end host_data
       if (ierr /= 0) stop 'cufftExecC2C failed'
       !$acc parallel loop collapse(3) present(fout, wdcs)
       do j = 1, ny
          do z = 1, nzl
             do x = 1, nkx
                if (j == 1 .or. j == ny) then
                   fout(x,z,j) = wdcs(x,z,j)*(0.5d0*s)
                else
                   fout(x,z,j) = wdcs(x,z,j)*s
                end if
             end do
          end do
       end do
       call ptoc(8)
       return
    end if
#endif
    !$acc parallel loop collapse(3) present(fin, wdct)
    do j = 1, nn2
       do z = 1, nzl
          do x = 1, nkx
             if (j <= ny) then
                wdct(x,z,j) = fin(x,z0+z,j)
             else
                wdct(x,z,j) = fin(x,z0+z,nn2+2-j)
             end if
          end do
       end do
    end do
    !$acc host_data use_device(wdct)
    ierr = cufftExecZ2Z(plan_dct, wdct, wdct, CUFFT_FORWARD)
    !$acc end host_data
    if (ierr /= 0) stop 'cufftExecZ2Z failed'
    !$acc parallel loop collapse(3) present(fout, wdct)
    do j = 1, ny
       do z = 1, nzl
          do x = 1, nkx
             if (j == 1 .or. j == ny) then
                fout(x,z,j) = wdct(x,z,j)*(0.5d0*s)
             else
                fout(x,z,j) = wdct(x,z,j)*s
             end if
          end do
       end do
    end do
    call ptoc(8)
  end subroutine dct_fwd

  !---------------------------------------------------------------------
  ! Chebyshev backward transform of a slab, stored into the z-slab
  ! z0+1..z0+nzl of a main array:  f_j = sum_k a_k cos(pi j k/N)
  !---------------------------------------------------------------------
  subroutine dct_bwd(nzl, z0, fin, fout, lsp)
    integer, intent(in) :: nzl, z0
    complex(dp), intent(in)  :: fin(nkx,nzb,ny)
    complex(dp), intent(out) :: fout(nkx,nz,ny)
    logical, intent(in) :: lsp
    integer :: x, z, j, jj, ierr
#ifdef SPNL
    if (lsp) then
       !$acc parallel loop collapse(3) present(fin, wdcs) private(jj)
       do j = 1, nn2
          do z = 1, nzl
             do x = 1, nkx
                jj = j; if (j > ny) jj = nn2 + 2 - j
                if (jj == 1 .or. jj == ny) then
                   wdcs(x,z,j) = fin(x,z,jj)
                else
                   wdcs(x,z,j) = 0.5d0*fin(x,z,jj)
                end if
             end do
          end do
       end do
       !$acc host_data use_device(wdcs)
       ierr = cufftExecC2C(plan_dcs, wdcs, wdcs, CUFFT_FORWARD)
       !$acc end host_data
       if (ierr /= 0) stop 'cufftExecC2C failed'
       !$acc parallel loop collapse(3) present(fout, wdcs)
       do j = 1, ny
          do z = 1, nzl
             do x = 1, nkx
                fout(x,z0+z,j) = wdcs(x,z,j)
             end do
          end do
       end do
       call ptoc(9)
       return
    end if
#endif
    !$acc parallel loop collapse(3) present(fin, wdct) private(jj)
    do j = 1, nn2
       do z = 1, nzl
          do x = 1, nkx
             jj = j; if (j > ny) jj = nn2 + 2 - j
             if (jj == 1 .or. jj == ny) then
                wdct(x,z,j) = fin(x,z,jj)
             else
                wdct(x,z,j) = 0.5d0*fin(x,z,jj)
             end if
          end do
       end do
    end do
    !$acc host_data use_device(wdct)
    ierr = cufftExecZ2Z(plan_dct, wdct, wdct, CUFFT_FORWARD)
    !$acc end host_data
    if (ierr /= 0) stop 'cufftExecZ2Z failed'
    !$acc parallel loop collapse(3) present(fout, wdct)
    do j = 1, ny
       do z = 1, nzl
          do x = 1, nkx
             fout(x,z0+z,j) = wdct(x,z,j)
          end do
       end do
    end do
    call ptoc(9)
  end subroutine dct_bwd

end module mod_fft
