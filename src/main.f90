!***********************************************************************
! simson_gpu : GPU port of SIMSON/blaq for temporal plane channel flow.
!
! Time integration exactly as blaq's bla.f: 3- or 4-stage low-storage
! Runge-Kutta for the nonlinear term, Crank-Nicolson for the viscous
! term, variable time step controlled by the CFL number.
!
! Usage:  simson_gpu [input.nml]      (default: chan.nml)
!***********************************************************************
program simson_gpu
  use mod_par
  use mod_fft
  use mod_solver
  use mod_io
  use openacc
  implicit none

  character(len=256) :: inpfile
  real(dp) :: anrk(4,2), bnrk(4,2), cnrk(4,2)
  real(dp) :: dtn, dtnp1, dtmax, an, bn, anp1, bnp1, cnp1, cflmax, cfl, cflp, tleft
  real(dp) :: tnext_save, wt0, wt1, wtl, retau_u, retau_l
  integer  :: it, istep, isave, ihist, nfull
  integer(8) :: c0, c1, crate, ca, cb_, cc_
  real(dp) :: wt_nl = 0d0, wt_lin = 0d0
  logical  :: vart, do_cfl, do_stat, stop_now
  character(len=256) :: fsave

  call get_command_argument(1, inpfile)
  if (len_trim(inpfile) == 0) inpfile = 'chan.nml'

  write(*,'(a)') ' *******************************************************'
  write(*,'(a)') ' *  simson_gpu - SIMSON/blaq channel flow on GPU         *'
  write(*,'(a)') ' *******************************************************'
  call read_input(inpfile)
  call acc_set_device_num(gpu_id, acc_device_nvidia)
  call system_clock(c0, crate)

  ! ---- initial field, sizes -------------------------------------------
  call read_header(init_file)
  if (nx <= 0) nx = nxf
  if (ny <= 0) ny = nyf
  if (nz <= 0) nz = nzf
  if (re_in > 0d0) re = re_in
  call setup_grid()
  if (slip_len > 0d0) then
     if (cflux .or. ibc /= 0) stop 'slip_len needs constant pressure gradient and ibc = 0'
     write(*,'(a,es12.4)') ' Slip length at both walls : ', slip_len
  end if
  write(*,'(a,3i6)')  ' Resolution nx,ny,nz  : ', nx, ny, nz
  write(*,'(a,2i6)')  ' Dealiased grid x,z   : ', nxp, nzp
  write(*,'(a,i3,a,2i6)') ' Scalars              : ', nsc, '    slabs nyb,nzb: ', nyb, nzb
  call read_roughness()
  call read_pfa()
  call fft_init()
  call solver_alloc()
  call read_field(init_file)
  !$acc update device(u, th)

  ! ---- Runge-Kutta coefficients (rkcoeff.f) ----------------------------
  anrk = 0; bnrk = 0; cnrk = 0
  anrk(1:3,1) = [8d0/15d0, 5d0/12d0, 3d0/4d0]
  bnrk(1:3,1) = [0d0, -17d0/60d0, -5d0/12d0]
  cnrk(1:3,1) = [0d0, 8d0/15d0, 2d0/3d0]
  anrk(1:4,2) = [8d0/17d0, 17d0/60d0, 5d0/12d0, 3d0/4d0]
  bnrk(1:4,2) = [0d0, -15d0/68d0, -17d0/60d0, -5d0/12d0]
  cnrk(1:4,2) = [0d0, 8d0/17d0, 8d0/15d0, 2d0/3d0]

  ! ---- time step control (rparambl.f) ----------------------------------
  vart = (dt <= 0d0)
  dtmax = 1d30
  if (dt < 0d0) dtmax = -dt
  if (pfa) then
     ! explicit linear damping: A*dt below the real-axis limit of the Runge-Kutta scheme
     if (maxval(pfa_a) > 0d0) dtmax = min(dtmax, 2d0/(maxval(pfa_a)*max(1d0, merge(pfa_fv, 1d0, pfa_v))))
     if (pfa_hs > 0d0 .and. pfa_as > 0d0) then
        dtmax = min(dtmax, 2d0/pfa_as)
        write(*,'(a,f9.5,a,es11.4)') '   solid block where w < 1: height', pfa_hs, '  coefficient', pfa_as
     end if
     write(*,'(a,es12.4)') ' Parametric forcing   : time step limited to ', dtmax
  end if
  dtn = dt
  if (nst == 3) cflmax = cflmaxin*sqrt(3d0)
  if (nst == 4) cflmax = cflmaxin*sqrt(8d0)

  ! ---- driving of the flow (bla.f) -------------------------------------
  if (cflux) then
     mflux = 4d0/3d0
     if (mflux_in > 0d0) mflux = mflux_in
     px = -2d0/re
     write(*,'(a,f12.8)') ' Fixed mass flux      : ', mflux
  else
     mflux = 0d0
     if (ibc == 4) then
        px = -(retau/re/2d0/sqrt(2d0))**2
     else
        px = -(retau/re)**2
     end if
     write(*,'(a,es16.8,a,f10.4)') ' Fixed pressure grad. : px =', px, '   Re_tau =', retau
  end if

  ! ---- first time step (getdt.f) ---------------------------------------
  if (vart) then
     call nonlin(.true., cflp, .false., .true., 0d0)
     cfl = cflp*pi + 2d0*abs(rot)
     dtn = cflmax/cfl
     write(*,'(a,es14.6)') ' First time step      : ', dtn
  end if
  dtn = min(dtn, dtmax)
  an = dtn*anrk(1,nst-2)
  cnp1 = 0d0
  dtnp1 = dtn
  anp1 = an
  bnp1 = 0d0
  bn = 0d0

  call prhs_init(anp1)
  if (debug_level > 0) then
     !$acc update host(omx, omz, pv, pomy)
     write(*,*) 'DEBUG prhs: max|omx|,|omz|,|pv|,|pomy|,|puw|', maxval(abs(omx)), maxval(abs(omz)), maxval(abs(pv)), maxval(abs(pomy)), maxval(abs(puw))
  end if

  it = 1
  nfull = 0
  isave = 0
  cfl = 0d0
  stop_now = .false.
  tnext_save = 1d30
  if (tsave_int > 0d0) tnext_save = (floor(t/tsave_int + 1d-9) + 1)*tsave_int
  open(newunit=ihist, file=hist_file, status='replace')
  write(ihist,'(a)') '# step  t  dt  CFL  px  Re_tau(upper)  Re_tau(lower)  U_bulk  U_centre'
  call system_clock(c1)
  wt0 = real(c1-c0,dp)/real(crate,dp)
  wtl = wt0
  write(*,'(a,f10.3,a)') ' Start-up wall time   : ', wt0, ' s'
  write(*,'(a,f14.6)')   ' Starting at t        = ', t
  write(*,*)
  flush(6)

  !====================================================================
  ! Time integration, one RK substep per pass (bla.f, label 1)
  !====================================================================
  do
     ! statistics are sampled on the field at the beginning of a full step
     do_stat = (ixys > 0 .and. mod(it-1,nst) == 0 .and. mod(nfull,max(ixys,1)) == 0 .and. t >= txys)
     do_cfl = (mod(it-1,icfl) == 0 .and. icfl > 0)

     ! nonlinear part (explicit)
     if (do_stat .and. mean3d) call mean_accum()
     call system_clock(ca)
     call nonlin(do_cfl, cflp, do_stat, .false., an+bn)
     !$acc wait
     call system_clock(cb_)
     wt_nl = wt_nl + real(cb_-ca,dp)/real(crate,dp)
     if (do_stat) then
        if (stat_n == 0d0) stat_t0 = t
        stat_n = stat_n + 1d0
        stat_t1 = t
     end if
     if (do_cfl) then
        cfl = (cflp*pi + 2d0*abs(rot))*dtn
        if (cfl > 10d0 .or. cfl /= cfl) then
           write(*,*) 'CFL*dt too high (or NaN). Stop.', cfl
           stop 2
        end if
     end if

     ! time step for the next full step
     if (vart .and. mod(it,nst) == 0) then
        tleft = min(tmax, tnext_save) - t - dtn
        if (cfl/cflmax > 10d0/9d0) then
           dtnp1 = dtn*cflmax/cfl
        else
           dtnp1 = dtn*(0.8d0 + 0.2d0*cflmax/cfl)
        end if
        dtnp1 = min(dtnp1, dtmax)
        if (0.5d0*dtnp1 < tleft .and. tleft < 4d0*dtnp1) then
           dtnp1 = tleft/aint(tleft/dtnp1 + 1d0)
        end if
     end if

     ! RK weights: this substep / next substep
     an = anp1
     bn = bnp1
     anp1 = dtnp1*anrk(mod(it,nst)+1,nst-2)
     bnp1 = dtnp1*bnrk(mod(it,nst)+1,nst-2)
     cnp1 = dtnp1*cnrk(mod(it,nst)+1,nst-2)

     ! linear part (implicit)
     ! mean3d with z-slabs: the field after the last substep is the one the next full step samples
     mean_slab = (mean3d .and. nzb /= nz .and. ixys > 0 .and. mod(it,nst) == 0 .and. &
                  mod(nfull+1,max(ixys,1)) == 0 .and. t + dtn >= txys)
     call linear_step(an, bn, anp1, bnp1)
     if (debug_level > 0) then
        !$acc update host(u, omx, omz, pv, pomy)
        write(*,*) 'DEBUG it', it, ' max|u|,|v|,|w|,|omx|,|pv|,|pomy|,|puw|', maxval(abs(u(:,:,:,1))), maxval(abs(u(:,:,:,2))), &
             maxval(abs(u(:,:,:,3))), maxval(abs(omx)), maxval(abs(pv)), maxval(abs(pomy)), maxval(abs(puw))
     end if
     !$acc wait
     call system_clock(cc_)
     wt_lin = wt_lin + real(cc_-cb_,dp)/real(crate,dp)

     it = it + 1

     if (mod(it-1,nst) == 0) then
        ! ---- a full time step is complete --------------------------------
        t = t + dtn
        nfull = nfull + 1
        retau_u = sqrt(re*abs(dudy_upp))
        retau_l = sqrt(re*abs(dudy_low))
        write(ihist,'(i9,8es18.10)') nfull, t, dtn, cfl, px, retau_u, retau_l, ubulk, ucl
        if (mod(nfull,ilog) == 0) then
           call system_clock(c1)
           wt1 = real(c1-c0,dp)/real(crate,dp)
           write(*,'(a,i8,a,f12.5,a,es11.4,a,f7.4,a,f9.3,a,f9.3,a,f8.5,a,f8.4,a)') &
                ' step', nfull, '  t=', t, '  dt=', dtn, '  CFL=', cfl, '  Re_tau(up/low)=', retau_u, ' /', &
                retau_l, '  Ub=', ubulk, '  [', (wt1-wtl)/real(ilog,dp), ' s/step]'
           wtl = wt1
           flush(6); flush(ihist)
        end if
        if (vart) dtn = dtnp1

        ! intermediate fields
        if (t + 0.5d0*dtn > tnext_save) then
           isave = isave + 1
           write(fsave,'(a,i4.4,a)') 'field_', isave, '.u'
           call exact_fields()
           !$acc update host(u, th)
           call write_field(trim(fsave))
           write(*,'(a,a,a,f12.5)') ' Wrote ', trim(fsave), ' at t=', t
           call write_stats(stat_file)
           call write_mean(mean_file)
           tnext_save = tnext_save + tsave_int
        end if

        ! stop criteria
        if (maxit > 0 .and. nfull >= maxit) then
           write(*,*) 'Stop: maximum number of time steps reached'
           stop_now = .true.
        end if
        if (t + 0.5d0*dtn > tmax) then
           write(*,*) 'Stop: final time reached'
           stop_now = .true.
        end if
        if (wallmax > 0d0) then
           call system_clock(c1)
           if (real(c1-c0,dp)/real(crate,dp) > wallmax) then
              write(*,*) 'Stop: wall-clock limit reached'
              stop_now = .true.
           end if
        end if
        if (stop_now) exit
     end if
  end do

  ! ---- final output ----------------------------------------------------
  call exact_fields()
  !$acc update host(u, th)
  call write_field(end_file)
  call write_stats(stat_file)
  call write_mean(mean_file)
  close(ihist)
  call system_clock(c1)
  wt1 = real(c1-c0,dp)/real(crate,dp)
  write(*,*)
  write(*,'(a,a)')        ' Final field written to ', trim(end_file)
  write(*,'(a,f14.6,a,i9)') ' Final time t = ', t, '   time steps: ', nfull
  write(*,'(a,f12.3,a,f10.5,a)') ' Total wall time ', wt1, ' s   (', (wt1-wt0)/max(nfull,1), ' s per time step)'
  write(*,'(a,f10.5,a,f10.5,a)') ' Per time step: nonlinear ', wt_nl/max(nfull,1), ' s, linear ', wt_lin/max(nfull,1), ' s'
  call prof_report(nfull)
end program simson_gpu
