# simson_gpu — GPU port of SIMSON/blaq for turbulent channel flow

`simson_gpu` is a new, compact implementation (about 4300 lines of Fortran 2008 with
OpenACC and cuFFT) of the numerical method of the SIMSON solver `blaq` (Yang's version,
`../blaq`), restricted to temporal plane channel flow (`fltype = 1`). It runs on one
NVIDIA GPU.

## Origin

This code is based on [SIMSON](https://github.com/KTH-Nek5000/SIMSON), the pseudo-spectral solver for
incompressible boundary-layer and channel flows developed at KTH Mechanics, Stockholm
(M. Chevalier, P. Schlatter, A. Lundbladh, D. S. Henningson, *SIMSON — A pseudo-spectral solver for
incompressible boundary layer flows*, Tech. Rep. TRITA-MEK 2007:07, KTH Mechanics, 2007). It follows the
numerical method, the file formats and the scaling of SIMSON's solver `bla`, in the version `blaq` named
above, and was verified against that code. Please acknowledge SIMSON by citing the report above when
publishing results obtained with `simson_gpu`. SIMSON's terms of use are in its
[COPYRIGHT](https://github.com/KTH-Nek5000/SIMSON/blob/master/COPYRIGHT) file.

Paths in this file that start with `../` (`../blaq`, `../cpu_ref`, `../runs/...`) point to the
development tree (original solver, CPU reference runs, run directories). They are not part of this
repository; `examples/` holds the set-up and evaluation scripts of the roughness-model cases.

## What is implemented (and where it comes from in blaq)

| Feature | blaq source | here |
|---|---|---|
| Fourier (x, z) / Chebyshev (y) discretisation, 3/2 dealiasing in x and z | `preprbl.f`, `getpxz_z.f`, `putpxz_z.f` | `mod_par`, `mod_fft`, `mod_solver` |
| Velocity–vorticity formulation, rotational form of the nonlinear term | `nonlinbl.f` | `nonlin` |
| Chebyshev-tau Helmholtz solver (`cim = .false.`) | `setmacrhs.f`, `trid.f`, `dcheb.f`, `icheb.f` | `mod_cheb` |
| Implicit step, boundary conditions `ibc = 0` (channel) and `ibc = 4` (open channel) | `linearbl.f`, `evald.f`, `evalbc.f`, `solvbc.f` | `linear_step`, `mean_step` |
| First-step right-hand sides | `prhs.f` | `prhs_init` |
| RK3 / RK4 low-storage + Crank–Nicolson, variable time step from the CFL number | `bla.f`, `rkcoeff.f`, `boxcfl.f`, `getdt.f`, `wcflbl.f` | `main.f90` |
| Constant pressure gradient (prescribed Re_tau) or constant mass flux | `bla.f`, `linearbl.f` | `main.f90`, `mean_step` |
| Passive scalar(s), Dirichlet walls, source term `+u` as hard-coded in Yang's `nonlinbl.f` | `nonlinbl.f`, `linearbl.f` | `nonlin`, `linear_step` (`source_u`) |
| Wall roughness by immersed-boundary forcing (`loctyp = 9`, `rgh_h.bin`) | `locf.f`, `rparambl.f` | `nonlin` (`&rough_nml`) |
| Modelled roughness by parametric forcing (`loctyp = 11` of the 2017 runs) | `locf.f` | `nonlin` (`&pfa_nml`, see "Parametric forcing") |
| SIMSON `.u` velocity files (read and write) | `rdiscbl.f`, `wdiscbl.f` | `mod_io` |

Not ported: boundary layers / spatial simulations (fringe), LES, MHD, SFD, adjoint,
perturbation mode, pressure solver, Chebyshev integration method, blaq's `xy.stat` /
plane / correlation output, blaq's other scalar boundary conditions (here: wall values or zero
flux, input `tbc`, which is not blaq's `tbc`),
`loctyp` other than 9.

Differences to blaq that are deliberate:

* Resolution is not compiled in. It is taken from the initial field, or set in the input
  file; in the second case the field is resampled spectrally (Fourier truncation/padding in
  x and z, Chebyshev interpolation in y).
* Input is a Fortran namelist file instead of `bla.i`.
* The unused "oddball" Fourier mode (z index nz/2+1) is written as zero; blaq leaves
  leftover data there.
* Statistics are written as a text file (`stat.dat`: plane- and time-averaged first and second
  moments of u, v, w and of every scalar: columns `T, TT, uT, vT, wT` for scalar 1, then
  `T2, TT2, uT2, vT2, wT2` for scalar 2, and so on).

## Build

    source env.sh        # NVIDIA HPC SDK 25.9 (nvfortran, OpenACC, cuFFT)
    make                 # -> ./simson_gpu      everything in double precision
    make PREC=sp         # -> ./simson_gpu_sp   nonlinear term in single precision: 3 to 4 times
                         #                    faster on RTX-class GPUs, see "Performance"
    make EXE=simson_gpu_test   # any other name for a test build (do not overwrite a binary in use)

## Run

    simson_gpu chan.nml

Example input (all entries are optional except the initial field):

    &run
      init_file = 'init.u'      ! SIMSON .u file (from bls, blaq, or simson_gpu)
      end_file  = 'end.u'
      nx = 0, ny = 0, nz = 0    ! 0: resolution of init_file; otherwise resample
      tmax = 1000.0             ! final time
      maxit = 0                 ! max number of full time steps (0: no limit)
      wallmax = 0.0             ! wall-clock limit in seconds (0: no limit)
      dt = 0.0                  ! > 0 fixed, 0 variable (CFL), < 0 variable with max |dt|
      nst = 4                   ! Runge-Kutta stages (3 or 4)
      cflmaxin = 0.8
      ilog = 100                ! log every ilog steps
      tsave_int = 0.0           ! write field_NNNN.u every tsave_int time units (0: off)
      gpu_id = 0
      nyb = 0, nzb = 0          ! slab sizes for the nonlinear / linear part (0: whole
                                ! domain at once; reduce to save GPU memory)
      prof = .false.            ! .true.: time the parts of a step (table at the end of the log;
                                ! synchronises the GPU after every kernel, so the run is a little slower)
    /
    &flow
      cflux = .false.           ! .false.: fixed pressure gradient, .true.: fixed mass flux
      retau = 180.0             ! px = -(retau/Re)^2 for cflux = .false.
      ibc = 0                   ! 0: channel (two no-slip walls), 4: open channel
      rot = 0.0
      slip_len = 0.0            ! > 0: slip length at both walls, u = l du/dn, w = l dw/dn, v = 0
                                ! (ibc = 0 and cflux = .false. only; see "Slip-length walls")
    /
    &scalar
      nsc = 0                   ! number of scalars (up to 16); all values below are lists, one entry per scalar
      pr = 0.71                 ! used if the scalar is not in init_file
      theta_low = 0.0, theta_upp = 0.0
      source_u = 1.0            ! scalar source term source_u*u (1.0 as in Yang's blaq)
      source_c = 0.0            ! uniform scalar source, added to source_u*u
      tbc = -1                  ! walls y = 0, 2 of the scalar: 0 values theta_low, theta_upp, 1 zero flux at
                                ! the lower wall, 2 at the upper wall, 3 at both; -1 automatic (values, except
                                ! for a conjugate-heat-transfer field at a wall inside the other material);
                                ! 4: a conducting slab continues behind both walls (slab_l, slab_t)
      slab_l = 0.0              ! tbc = 4: thickness of the slab behind each wall of the box
      slab_t = 0.0              ! tbc = 4: temperature at the outer surface of the slab
      ncht = 0                  ! conjugate heat transfer: number of fluid/solid pairs; pair m = scalars 2m-1, 2m
      cht = .false.             ! .true. is the same as ncht = 1
      cht_k = 1.0               ! conductivity ratio k_s/k_f, one value per pair
      cht_c = 1.0               ! heat capacity ratio (rho c)_s/(rho c)_f, one value per pair
      cht_qs = 0.0              ! heat source in the solid (dT_s/dt = ... + cht_qs), one value per pair
      cht_delta = 0.0           ! thickness of the coupling layer: 0 rgh_delta, < 0 grid cells along the normal
      cht_gain = -1.0           ! proportional gain of the coupling forcing (< 0: rgh_ampl/2)
      cht_gain_i = -1.0         ! integral gain (< 0: rgh_ampl2 if rgh_tau > 0, else 0)
      cht_neu = 1               ! flux-side target: 1 current, 0 first version (see below)
    /
    &stats
      ixys = 10                 ! sample every ixys time steps (0: off)
      txys = 0.0                ! start time of the statistics
      stat_file = 'stat.dat', hist_file = 'history.dat'
      stat_mask = .true.        ! rough_mode 2: sums over the fluid points only (solid field of a
                                ! conjugate pair: solid points only), divided by all points of the plane
      mean3d = .false.          ! .true.: time-mean velocity as a function of x, y, z, written as a
      mean_file = 'mean.u'      ! SIMSON .u file together with stat.dat (slab mode allowed)
    /
    &rough_nml
      rough = .false.           ! immersed-boundary roughness (blaq loctyp = 9)
      rough_file = 'rgh_h.bin'  ! same file format as blaq
      rough_mode = 0            ! 0: blaq sharp mask, 1: mirror forcing on the height map,
                                ! 2: mirror forcing on a signed distance function (see below)
      sdf_file = 'sdf.bin'      ! rough_mode = 2
      rgh_delta = 0.05          ! thickness of the forced layer below the surface (modes 1, 2);
                                ! < 0 (mode 2): |rgh_delta| grid cells along the surface normal
      rgh_smooth = 2            ! target in the layer: 1 linear, 2 cosine, 3 mass-consistent weights,
                                ! 4 fitted continuation with a solenoidal cutoff (3, 4: mode 2)
      rgh_np = 2                ! rgh_smooth 4: fluid probes per normal (1 to 3)
      rgh_hp = -1.0             ! rgh_smooth 4: probe spacing; < 0 in grid cells along the normal,
                                ! > 0 as a length, 0: layer thickness / rgh_np
      rgh_cut = 2               ! rgh_smooth 4: cutoff 1 (1-eta)^3, 2 quintic step (flat at the surface)
      rgh_ext = 3               ! rgh_smooth 4: target in the solid: 0 odd reflection of the fit,
                                ! 1 continuation, 2 mirror image, 3 continuation at the wall
                                ! changing into the mirror image (see below)
      rgh_th2 = 0.5             ! rgh_smooth 4: part of the layer over which rgh_ext = 3 changes over
      rgh_ff = 1.0              ! rgh_smooth 4: feed-forward of the viscous force of the target (0: off)
      rgh_gn = 1.0              ! factor on the proportional gain for the wall-normal error in the layer
      rgh_gni = -1.0            ! same for the integral gain (< 0: 0 for rgh_smooth 4, 1 otherwise)
      rgh_kw = -1.0             ! rgh_smooth 4: >= 0: fit through the velocity found at the wall
      rgh_lnorm = 1             ! cell measure along the normal: 1 sum |n_i| dx_i, 2 Euclidean
                                ! (2 for rough surfaces, see "Rough surfaces")
      rgh_adv = .true.          ! .false.: no nonlinear term inside the solid, time step from the fluid only
      rgh_pcos = -2.0           ! rgh_smooth 4: >= -1 (e.g. 0.5): layer points whose probes reach another wall
                                ! (crevices and ridges of a few cells) are forced to zero velocity instead
      rgh_list = .true.         ! rgh_smooth 4 with two probes: precomputed list of the layer points (faster)
      rgh_nfree = .false.       ! force only the tangential velocity in the layer (mode 2)
      rgh_tau = 0.0             ! leak time of the integral term (0: none, as in blaq)
      rgh_ampl_in = -1.0        ! > 0: overrides the gain stored in rough_file (mode 2 default 100)
    /

Scaling is the one of blaq's channel flow: lengths in channel half-heights, velocities in
the laminar centreline velocity, Re from the initial file. `history.dat` contains one line per
time step (time, dt, CFL, pressure gradient, Re_tau at both walls, bulk and centreline velocity).

## Performance

Time per time step (four substeps, nonlinear plus linear part) on one RTX A5000, 192 x 129 x 192,
before and after the optimisation of December 2026:

| case | before | double precision | nonlinear term single (`PREC=sp`) |
|---|---|---|---|
| velocity only | 0.201 s | 0.167 s | 0.048 s |
| + 2 scalars | 0.375 s | | 0.091 s |
| flat immersed walls, 1 conjugate pair + 1 scalar | 0.663 s | 0.434 s | 0.136 s |

(`../runs/perf`: cases p1, p2, p3, `run.sh`; the empty entry was not measured after the last
changes.) The Thakkar roughness on 256 x 193 x 128 (velocity only, `../runs/thakkar/timing`) on an
RTX A6000: 0.308 s per step before, 0.178 s in double precision, 0.064 s with `PREC=sp` (forcing one
fifth of it; before the list kernel the forcing was one half of the step).

Where the time went, and what was changed:

* **Double precision is slow on these GPUs.** RTX A5000/A6000 (and consumer RTX cards) compute in
  double precision at about 1/30 of their single-precision rate. A batch of 129 two-dimensional
  transforms of 288 x 288 takes 3.2 ms in double and 0.27 ms in single precision; divisions are worse.
  The transforms were half of a step.
* **`make PREC=sp`**: the physical-space arrays and the transforms of the nonlinear term are single
  precision (2D FFTs, the products, the forcing, and the Chebyshev transforms of quantities that
  only enter the nonlinear term). The state of the time integration (Chebyshev coefficients of the
  partial right-hand sides), the Helmholtz solves and the mean flow stay in double precision, and so
  do the fields that are written (`exact_fields` transforms them again in double before output).
  The nonlinear term then carries a relative error of 1e-7 per evaluation. Check: turbulent channel
  at Re_tau = 182, 600 time units from the same field (`../runs/r180_192sp` against `r180_192b`):
  bulk velocity +0.05%, against Lee & Moser U+ within 0.15%, peaks of u'u', v'v', w'w', u'v' within
  -0.9, -0.4, -0.9, -0.3% (the double-precision run: 0.06%, -2.2, -0.4, +0.7, -0.3%), i.e. the same
  within the sampling error. After 20 steps the fields differ from blaq by 2e-7 instead of 1e-14, so
  the comparison with the CPU reference needs the double-precision build.
* **Implicit step**: the per-wavenumber solve made about fifty sequential sweeps along y (several for
  solutions that the channel does not use) with seven divisions per row. `modes_fast` does the same
  arithmetic in six sweeps for the velocities and three per scalar (`tau_up` sets up the matrix,
  forms the right-hand side and eliminates in one backward loop; row coefficients from a table).
  2.5 times faster; the open channel (`ibc = 4`) keeps the general loop.
* **Chebyshev transforms**: the work array keeps the layout of the fields (strided cuFFT plan), so the
  copies in and out are contiguous (15% faster).
* **Immersed-boundary forcing**: the cubic interpolation searched the wall-normal index in a loop
  over all y points and recomputed the stencil for every velocity component and field; now the
  index comes from the Chebyshev mapping, one stencil serves all fields, the weights are formed
  without divisions, and the layer thickness is tabulated. For the default `rgh_smooth = 4` the layer
  points are a list with precomputed stencils and target coefficients (`ibm_list`: the target is
  linear in the probe values, everything else is geometry). Roughness forcing 3.7 times faster.
* **Conjugate heat transfer**: five backward FFTs per pair and substep were not used (the solid
  field has no advection; both fields are already in physical space for the coupling).

The double-precision build still agrees with the blaq reference runs to 1e-14 (`../runs/perf/regress.sh`
runs the five CPU comparisons and three GPU baselines). Not done: a half-length Chebyshev transform
(would save about 5%) and fusing the transforms with the solve.

## Immersed-boundary forcing beyond blaq (`rough_mode`)

`rough_mode = 0` is blaq's `loctyp = 9`: every collocation point below the surface is driven to
zero velocity by a proportional-integral feedback force. The surface is then only known to within
one grid spacing (staircase).

`rough_mode = 1` (height map) and `rough_mode = 2` (signed distance function, any geometry) place
the surface between the grid points, after Mohd-Yusof (CTR Annual Research Briefs 1998): in a layer
of thickness `rgh_delta` below the surface the target is the weighted velocity of the mirror point
on the fluid side, so that the velocity passes through zero at the surface itself. Deeper inside
the target is zero. Mode 2 mirrors along the surface normal (gradient of the signed distance) and
interpolates with 4-point Lagrange polynomials in x, y and z; both modes need `nyb = ny`.

Signed-distance file for mode 2 (raw binary, little endian): `int32 nxp, nzp, ny`, then
`real64 phi(nxp, nzp, ny)` with x fastest, on the dealiased grid `x_i = (i-1) xl/nxp`,
`z_k = (k-1) zl/nzp` and `y_j = 1 + cos(pi (j-1)/(ny-1))` (j = 1 is the upper wall); phi > 0 in the
fluid. `tools/sdftools.py` writes such files.

Weights in the layer (`rgh_smooth`, eta = depth / `rgh_delta`):

* 1, 2: all velocity components reversed, weight `1 - eta` or `(1 + cos(pi eta))/2`.
* 3 (mode 2 only): tangential components reversed with weight `(1-eta)^2 (1 - 2.5 eta)`, which has
  no net flux in the layer; normal component mirrored evenly with weight `(1-eta)^3`. Use this on
  sloped or curved surfaces: plain reversal carries a net flux along the wall inside the solid and
  the flow then leaks through the surface.

* 4 (mode 2 only, recommended on curved surfaces): see the next section.

On sloped or curved surfaces the targets 1 to 3 are not exactly divergence-free, and blaq's
integral term then grows without bound (the flow never becomes steady). `rgh_tau > 0` adds a leak,
`d(rint)/dt = error - rint/rgh_tau`, which limits the low-frequency gain to
`rgh_ampl/2 + rgh_ampl2*rgh_tau`. Tested: `rgh_tau = 10` with the default gains is stable;
a 100 times larger effective gain diverges. On flat walls the target is reachable and no leak is
needed.

### Curved surfaces and turbulent flow: fitted continuation (`rgh_smooth = 4`)

Recommended for `rough_mode = 2` on flat and smoothly curved surfaces; everything else is the default:

    rgh_smooth = 4, rgh_delta = -5.0, rgh_tau = 10.0, rgh_ampl2 = 100.0, rgh_ampl_in = 100.0

On irregular rough surfaces in turbulent flow use `rgh_ampl2 = 0.0` (no integral term) and
`rgh_lnorm = 2` instead, see "Rough surfaces" below.

Why the weights 1 to 3 stall on curved walls: the mirrored target has a jump of the second
derivative at the surface (about 9 tau_w/delta for type 3). The spectral grid cannot represent it
and answers with a slip velocity of about (9 tau_w/delta) dx^2/16 where the wall shear is high, so
a thinner layer makes the error larger, not smaller. Type 4 builds the target as follows.

1. Fit. Along the normal through every point of the layer a polynomial
   g(n) = c1 n + c2 n^2 (+ c3 n^3) is fitted, each Cartesian component separately, through zero at
   the surface and `rgh_np` probes in the fluid at spacing `rgh_hp`. The default spacing is one
   grid cell along the normal. Probes closer to the wall than two cells are interpolated with a
   stencil shifted to the fluid side, so that they do not read forced solid points.
2. Target in the solid (`rgh_ext`), d = depth below the surface:
   * 0: odd reflection `-g(d)` of all components,
   * 1: continuation `g(-d)`, the polynomial itself: value, slope and curvature are continuous
     across the surface,
   * 2: mirror image, tangential part odd, normal part even (solenoidal like the fluid field, but
     the curvature of the tangential velocity changes sign at the surface),
   * 3 (default): continuation next to the surface, changing into the mirror image within the
     upper part `rgh_th2` of the layer (the curvature term c2 is multiplied by `2 W2 - 1`, W2 a
     quintic step over `rgh_th2*delta`).
3. Cutoff by a vector potential: target = `W(eta) ue + W'(d) [tangential part of the integral of
   ue from 0 to d]`. This is divergence-free and carries no net flux along the wall, so nothing
   leaks through the surface. `rgh_cut = 2` uses `W = 1 - 10 eta^3 + 15 eta^4 - 6 eta^5`, flat at
   the surface, so the cutoff adds no kink there (`rgh_cut = 1`, kinked, is five times worse).
   With the layer thickness given in cells, `W` also varies along a curved surface; the
   corresponding wall-normal part of the target is included.
4. Forcing: all three components are forced; the wall-normal part of the error only
   proportionally (`rgh_gni = 0`). A full proportional-integral force on the normal part shifts
   the flow rate over the wavy wall by +0.2 to +1%, no normal force at all (`rgh_nfree`) lets
   the normal velocity fluctuate at the wall in turbulent flow.
5. Feed-forward (`rgh_ff = 1`): the viscous force that the target itself needs,
   `-(1/Re) d2(target)/dn2`, is applied directly, which halves the tracking error in the layer.

What decides the accuracy in turbulent flow is the curvature c2 at the surface. Near a wall the
part of the tangential velocity that carries in-plane divergence is bent strongly by the wall
pressure gradient (it deviates 28% from its wall tangent at y+ = 1.4), while the part that
carries wall-normal vorticity is straight up to y+ = 4. A target without the right curvature at
the surface (mirror images, or probes several wall units away) lets this part slip: u and w
fluctuate at the wall with 0.03 to 0.09 u_tau, the origin seen by the turbulence shifts, and the
log law drops by 0.4 to 0.5 wall units although the mean velocity is zero at the wall. Hence the
close probes and the continuation next to the surface. Deeper in the layer the continuation is
a poor guide (on the wavy wall it grows to 1.5 times the mirror image and leaves a slip of 3 to
4% of the maximum velocity at the crest), hence the change to the mirror image there.

Layer thickness: `rgh_delta < 0` sets it to `|rgh_delta|` grid cells measured along the local
normal, `|n_x| dx + |n_y| dy(y) + |n_z| dz` with the spacings of the `nx`, `ny`, `nz` grid, so it
follows the Chebyshev clustering. The layer has to be resolved (five cells; four were still acceptable
in the laminar tests), it has to fit into the solid, and it should stay below about a
third of the radius of curvature and of the gap width. Five cells are recommended. Six are
slightly more accurate on well-resolved laminar cases, but worse on coarse grids and in the
turbulent test (tables below). A leak is still needed (`rgh_tau = 10`): without it the flow
creeps for hundreds of time units, and proportional forcing alone is not accurate enough.
The explicit time step limits the gain: `rgh_ampl_in/2 * dt` was 1.4 in the turbulent test.

Tests (`../runs/sdf_tests`, `../runs/ibm_turb`), type 4 with the recommended line above (five
cells) and with six cells.

Laminar flow over a wavy wall (y = 0.5 + 0.25 sin(pi x), Re = 200, `scan2.py`), bulk velocity
against body-fitted OpenFOAM and rms velocity error in units of the maximum velocity:

| grid (nx x ny) | type 4, 5 cells | type 4, 6 cells | type 3 (delta 0.15) | sharp mask | CaNS level-set IBM |
|---|---|---|---|---|---|
| 128 x 129 | -0.02%, 1.2e-3 | +0.06%, 7.7e-4 | +1.23%, 5.8e-3 | +0.76%, 9.0e-3 | -0.04%, 1.2e-3 |
| 64 x 97 | +0.38%, 2.7e-3 | +0.18%, 1.5e-3 | -0.17%, 2.9e-3 | -4.99%, 2.4e-2 | +0.18%, 3.6e-3 |
| 32 x 65 | +1.8%, 1.6e-2 (4 cells: +0.8%, 1.4e-2) | +4.7%, 3.1e-2 | | | +1.53%, 1.3e-2 |

Laminar flow along ridges (y = 0.5 + 0.25 sin(pi z), `ridge_test.py`, spectral reference on a
wall-fitted mapping):

| grid (nz x ny) | type 4, 5 cells | type 4, 6 cells | type 3 (delta 0.15) | sharp mask |
|---|---|---|---|---|
| 128 x 129 | -0.01%, 3.6e-4 | +0.02%, 2.5e-4 | +0.28%, 1.6e-3 | +0.57%, 5.2e-3 |
| 64 x 97 | +0.09%, 7.8e-4 | +0.06%, 6.0e-4 | +0.38%, 2.1e-3 | -0.41%, 4.8e-3 |
| 32 x 65 | +0.16%, 6.0e-3 | +0.91%, 9.0e-3 | | |

Laminar flow between flat immersed walls (`flat5.py`, exact solution): the wall ends up within
0.06 grid cells of its nominal position (velocity at the wall divided by the wall shear), with
either sign depending on where the surface and the end of the layer fall on the grid. In units of
the maximum velocity this is

| walls at | Chebyshev points | max error, 5 cells | max error, 6 cells |
|---|---|---|---|
| y = 0.5, 1.5 | 65 | 1.1e-2 | 6.3e-3 |
| y = 0.5, 1.5 | 97 | 1.2e-2 | 4.0e-3 |
| y = 0.5, 1.5 | 129 | 2.7e-3 | 6.8e-4 |
| y = 0.1, 1.9 | 129 | 6.3e-4 | 7.7e-4 |
| y = 0.05, 1.95 | 129 | 5.3e-4 | 8.1e-4 |

If the layer does not fit into the solid the run fails (walls at 0.05 on 97 points with six
cells) or the result is useless (walls at 0.5 on 33 points: error 0.2).

Turbulent channel between flat immersed walls at y = 0.05 and 1.95 (192 x 129 x 192, box
15 x 2 x 8, Re_tau = 182 on the effective half-height, first grid spacing at the immersed wall
1.5 wall units, 20 h/u_tau averaging; `compare_ibm.py`, `wall_stats.py`, `wall_extrap.py`).
Differences to the body-conforming run on the same grid (U_b+ = 15.693, U_c+ = 18.265), which
agrees with Lee & Moser (2015). The values at the wall are extrapolated from the first three
fluid nodes:

| forcing | U_b | U_c | max dU+ | peak u'u' | peak v'v' | peak w'w' | peak u'v' | U+ at the wall | rms u, v, w at the wall (+) |
|---|---|---|---|---|---|---|---|---|---|
| sharp mask (`rgh_smooth = 0`) | -0.16% | -0.53% | 1.16 | -0.2% | -0.2% | +0.2% | +1.7% | +1.13 | 0.42, 0.016, 0.22 |
| mirror image, probes at delta/2 and delta (`rgh_ext = 0, rgh_hp = 0, rgh_ff = 0`), 5 cells | -2.92% | -2.65% | 0.52 | -4.3% | +0.6% | +1.4% | +0.7% | -0.005 | 0.047, 0.020, 0.093 |
| mirror image, probes at one cell (`rgh_ext = 2, rgh_kw = 1`), 5 cells | -2.13% | -2.12% | 0.39 | -3.1% | +0.2% | +1.4% | +0.5% | +0.010 | 0.026, 0.016, 0.053 |
| type 4, 5 cells (recommended) | -0.79% | -0.75% | 0.16 | -1.0% | -0.2% | +0.3% | +0.3% | +0.000 | 0.019, 0.007, 0.023 |
| type 4, 6 cells | -1.48% | -1.24% | 0.36 | -0.4% | -2.1% | -1.2% | +1.0% | -0.030 | 0.006, 0.006, 0.021 |

The sharp mask has nearly the right bulk velocity but for the wrong reason: the wall velocity
is 1.1 u_tau and the fluctuations at the wall are those of y+ = 1 (the errors cancel in U_b; the
profile is off by 1.2 wall units next to the wall). With type 4 the bulk velocity is 0.8% low,
all stress peaks are within 1%, and the remaining slip fluctuation at the wall is 0.02 u_tau.

Variants with six cells all gave the same result within the averaging scatter of about 0.3%:
pure continuation (`rgh_ext = 1, rgh_th2 = 0`) -1.37%, full PI force on the wall-normal error
(`rgh_gni = 1`) -1.39%, the centred probe stencil with pure continuation -1.12%; the latter
with five cells -0.82%. So in turbulent flow over a flat wall the change to the mirror image
and the wall-normal gain do not matter for the mean flow (the change halves the wall-normal
fluctuation at the wall, 0.006 against 0.015 u_tau); they matter on curved walls. The layer
thickness does matter, and why six cells are worse is not settled. Part of it is the wall
position: in this geometry the laminar test gives -0.019 cells with six and +0.004 cells with
five cells, and the turbulent runs show the same shift (U+ at the wall above). Six cells also
take 0.046 of the 0.05 available below the surface.

### Rough surfaces (`../runs/thakkar`)

Test case: the irregular roughness of Thakkar et al. at k+ = 15, Re_tau = 180, velocity only,
against plane-averaged profiles of a body-fitted Nek5000 run. Both walls carry the (mirrored)
height map, mean planes at y = 0.1 and 1.9 (delta = 0.9), box 5.062 x 2 x 2.528; the map is an
exact 2 x 2 tiling, so the unique surface is 2.81 x 1.40 delta. Peak to valley 24 wall units,
rms slope 0.30 (up to 2.2), radius of curvature 25 wall units in the median and below 9 on a
tenth of the surface. `setup.py` writes the signed distance (exact within a band around the
surface), the initial field and the namelist; `compare.py` evaluates `stat.dat` against the
reference, `slip.py` the velocity left at the surface in a saved field.

Settings used (everything else default):

    rgh_smooth = 4, rgh_delta = -4.0 (coarse grid) or -5.0, rgh_lnorm = 2, rgh_ampl2 = 0.0, rgh_ampl_in = 100.0

Two of them differ from the recommendation for flat and wavy walls above, both for a reason
found the hard way:

* **No integral term (`rgh_ampl2 = 0`).** With the leaky integral term (`rgh_ampl2 = 100,
  rgh_tau = 10`) the forcing is noisy on this surface in turbulent flow: the velocity left at the
  surface was 0.77 u_tau rms (0.5 u_tau even on the well-resolved parts), crevices of three to
  four cells carried up to 13 u_tau, velocities of the order of the bulk velocity appeared inside
  the solid, and the time step was 2.7 times smaller. Without it the velocity at the surface is
  0.19 u_tau rms on the same grid. The low-frequency gain of the leaky integral (20 times the
  proportional one) acts on more forced points than the truncated Fourier series has degrees of
  freedom; on a surface with features of a few cells the forces of neighbouring points then work
  against each other. A twice larger proportional gain does not reduce the 0.19 further, and a
  short leak (`rgh_tau = 0.2`) is equivalent to no integral term. On the flat immersed walls of
  the turbulent test above the integral term does no harm (0.02 u_tau), and in the laminar
  wavy-wall tests it is needed for the last percent of the flow rate.
* **Euclidean cell measure (`rgh_lnorm = 2`).** The default measure `|n_x| dx + |n_y| dy + |n_z| dz`
  makes the layer 15 to 28 wall units thick where the surface is steep (dx+ = 4), thicker than
  the roughness itself; the velocity at the surface is then 0.42 instead of 0.19 u_tau rms.
  With `rgh_lnorm = 2` four cells are 7 wall units in the median.

Statistics: with a signed distance the sums in `stat.dat` run over the fluid points only
(`stat_mask`), divided by all points of the plane; divide by the fluid fraction of the plane
(from the signed distance) to get fluid averages, which is what the reference contains for the
mean velocity. Velocities inside the solid therefore do not enter. The second moments of `stat.dat`
give the fluctuations about the plane mean, i.e. turbulent plus dispersive stresses. The stresses
of the reference profile are the turbulent part only (fluctuations about the local time mean); its
dispersive part was computed from the time-averaged Nek5000 field of the same case
(`nek_dispersive.npz`, available above y+ = -1.8), and `compare.py` compares totals with totals.
The dispersive part of a simson_gpu run can be estimated from saved fields (`disp.py`).

Not needed once the integral term is off (no measurable difference in the velocity at the
surface or in the time step): `rgh_adv = .false.` (no nonlinear term inside the solid) and
`rgh_pcos` (zero target for layer points whose probes reach another wall; 2.5% of the layer points
on the coarse grid, 0.4% on the fine one). The runs below have `rgh_pcos = 0.5`.

Results (`PREC=sp` build; differences to Nek5000 with U_b+ = 13.70, U_c+ = 16.25; dU+ is the mean
difference over 27 < y+ < 81 above the mean plane; stress peaks: turbulent plus dispersive on both
sides, Nek5000 6.58, 0.705, 1.178, 0.729):

| grid | dx+ = dz+ | layer | averaging | U_b | U_c | dU+ | peak u'u' | peak v'v' | peak w'w' | peak u'v' | velocity at the surface (rms, +) | s per step (A6000) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 256 x 193 x 128 | 4.0 | 4 cells (7 wall units) | 45 delta/u_tau | -1.2% | -1.3% | -0.15 | -3.0% | -0.2% | +0.1% | -1.0% | 0.23 | 0.064 |
| 384 x 257 x 192 | 2.6 | 5 cells (6.5 wall units) | 48 delta/u_tau (two runs) | -0.9% | -0.7% | -0.14 | -2.6% | +1.4% | +3.3% | -0.7% | 0.13 to 0.14 | 0.19 |

(`thakkar_c256_n2_etc_f384_n_etc.png` and `..._layer.png` in the run directory.) Notes:

* The bulk velocity is about 1% below the reference on both grids, and it is not known better
  than to about 0.5%. Consecutive windows of 15 delta/u_tau within one run agree to 0.2% (coarse:
  -1.2, -1.1, -1.4%; fine, run `f384_n`/`f384_n2`: -1.1, -1.3%), but a second fine run with
  identical settings started from another field (`f384_m`, 18 delta/u_tau, no trend over its
  window) gave -0.4%, with U_c -0.0% and dU+ -0.07. The fine-grid row is the average over both
  (30 and 18 delta/u_tau); whether the second run would come down with more time or the flow has
  slow variations of this size in this box (the roughness is periodic with 1.4 delta in z) is open.
  A layer of five instead of four cells on the coarse grid changed nothing (same window: -2.9%
  both, see the next point).
* The bulk velocity adjusts slowly at constant pressure gradient (e-folding time about
  U_b+/2 = 7 delta/u_tau). After the change of the forcing the coarse run needed about 25 delta/u_tau to
  come from -6.8% to -1.2%; a window started too early showed -2.9%.
* Mean momentum balance: the total shear stress (viscous, turbulent and dispersive) above the
  roughness is 0.994 to 1.002 of (1 - z) in the runs here and 1.006 (z = 0.12) to 0.988 (z = 0.8)
  in the reference, so neither side has a visible bias in the friction velocity. The flat
  immersed walls of the test above gave -0.8% in U_b with this forcing.
* Stresses near the roughness: the dispersive part is as large as the turbulent one up to y+ = 4
  (u'u'+ at the mean plane: 0.10 turbulent, 0.19 dispersive, in both codes) and still 0.25 to 0.3
  at the peak of u'u'. Compared like for like the fine grid follows Nek5000 through the roughness
  layer: u'u'+ over 0 < y+ < 5 total 1.27 against 1.25, turbulent 0.67 against 0.63; at the mean
  plane turbulent 0.104 against 0.104 and dispersive 0.188 against 0.185; coarse grid total 1.09
  against 1.01 over 0 < y+ < 5 (the bands are averages over the grid points of each run). The peak
  of u'u' is 2.6 to 3.0% below the reference on both grids.
* Inside the roughness layer the mean velocity follows the reference including the weak
  backflow in the valleys (mean difference 0.08 u_tau on the coarse and 0.01 u_tau on the fine
  grid below y+ = -5). What remains above the reference there are the turbulent fluctuations in
  the valleys, mainly wall-normal: v'v'+ below the mean plane 0.02 to 0.03 on the coarse and 0.01
  on the fine grid against 0.005, u'u'+ below y+ = -5 0.028 and 0.011 against 0.008. They are of
  the size of the square of the velocity left at the surface and shrink with the resolution.
* Time step: 0.014 (coarse) and 0.009 (fine) at `cflmaxin = 0.8`; one delta/u_tau costs 100 s on the
  coarse and 400 s on the fine grid.

With the settings recommended for flat and wavy walls (integral term on, default cell measure) the
same case does not work: on the coarse grid the layer is thicker than the roughness and the time
step collapses; with `rgh_lnorm = 2` and `rgh_adv = .false.` the run is stable but gives U_b -6.8%, a log-law
deficit of one wall unit and u'u'+ of 10 in the valleys.

Resolution: the 256 x 193 x 128 grid (dx+ = dz+ = 4, about six cells per median radius of
curvature, seven Chebyshev intervals per 10 wall units at the mean plane) is sufficient for the
mean flow and the stresses above the roughness; the finer grid mainly cleans up the valleys.

## Parametric forcing approach for modelled roughness (`pfa`)

Roughness is not resolved but
represented by a volume force in a layer above the wall (Busse & Sandham 2012; Forooghi et al.,
Int. J. Heat Fluid Flow 71, 2018; Schaefer et al., J. Fluid Mech. 930 A7, 2022):

    F_x = -(A + B |u|) u,   F_z = -(A + B |w|) w,   F_y = 0

A (viscous drag, 1/time) and B (form drag, 1/length) are functions of the height d above a reference
level y0(x,z); a weight w(x,z) between 0 and 1 says where the force acts (1 on rough patches).

    &pfa_nml
      pfa = .false.
      pfa_file = 'pfa.bin'
      pfa_fa = 1.0, pfa_fb = 1.0   ! factors on A and B of the file (retuning of k_K, c_D without a new file)
      pfa_amax = 0.0               ! > 0: upper bound of A (A grows like 1/porosity^3 towards the wall)
      pfa_upper = .false.          ! also below the upper wall (mirror image)
      pfa_v = .false.              ! .true.: the wall-normal velocity is forced as well (as in the 2017 SIMSON runs)
      pfa_vmag = .false.           ! with pfa_v: F_y = -pfa_fv (A + B |u_vec|) v, velocity magnitude instead of |v|
      pfa_fv = 1.0                 ! factor on the wall-normal force
      pfa_hs = 0.0                 ! > 0: solid block of this height above each forced wall where w < 1
      pfa_as = 0.0                 !      (smooth patch): F_i = -(1 - w) pfa_as u_i on all three components
    /

File `pfa.bin` (raw binary): `int32 nxp, nzp, nt, real64 dmax`, then `real64 A(nt), B(nt)` at the heights
d = (i-1) dmax/(nt-1) (linear interpolation, zero above dmax), `y0(nxp,nzp)`, `w(nxp,nzp)` on the dealiased
grid, x fastest. `tools/pfatools.py`: `write_pfa`, `geometry` (porosity, wetted and frontal area per
volume of a height map as functions of the height) and `model_functions` (A = k_K nu s^2/eps^3,
B = c_D s_f/2; k_K = 25, c_D = 1.5 in Forooghi et al.).

* The force is explicit in time; the time step is limited to 2/max(A), 2/(pfa_fv max(A)) with `pfa_v`
  and 2/pfa_as with the block. Use `pfa_amax` if this limit is below the convective one.
* **Together with the immersed boundary.** With `rough_mode = 2` the force acts only where the signed
  distance is positive, so smooth elevated parts of the wall are the immersed solid and the modelled
  roughness sits in the recess between them; y0 is then the floor of the recess. With the blaq mask
  (`rough_mode = 0`) set w = 0 over the elevated parts.
* Checks (`../runs/pfa_tests/`): `lam_check.py`, laminar flow against the ordinary differential
  equation: uniform A and uniform B to round-off, A and B varying in a wall layer 1e-3 with 65 points.
  `setup_orig.py`, `compare_orig.py`, `orig_stat.py`: reruns of the SIMSON cases
  `spanwise_hetero_homomodel/k30/zero_L10` and `top_L10` (open channel, Re_tau = 500, strips of
  modelled roughness, in `top_L10` between elevated smooth strips with the blaq mask). In the
  original the flow is along z and all three components are forced.

### Calibrated layer, lowered wall and smooth patches without immersed boundary

Set-up and evaluation scripts: `examples/pfa_calibration`, `examples/minimal_channel`, `examples/pfa_hetero`.
Reference units: delta from the melt-down plane (mean roughness height) to the centre, u_tau^2 = -dp/dx delta.

* **Calibration.** For the Jelly & Busse roughness (k_avg = 0.119 delta, k_max = 0.225 delta) at Re_tau = 180,
  A(y) and B(y) were fitted to the drag of a resolved immersed-boundary simulation (`fit.py`, table
  `fit0c.txt`, zero above the highest crest). Forcing u and w alone leaves too much Reynolds shear stress
  above the crests (dU+ 4.54 against 3.99 of the resolved case); damping v with the velocity magnitude,
  `pfa_v = .true., pfa_vmag = .true., pfa_fv = 2.0`, gives dU+ = 4.01 and the mean profile within 0.09 u_tau.
* **Lowered wall.** In the lower 91 % of the mean roughness height A is at its upper bound and the mean
  velocity is below 0.03 u_tau. This part can be replaced by the no-slip wall of the box, placed
  0.0107 delta below the melt-down plane, with the table starting there. dU+ at Re_tau = 180:

  | wall | dU+ |
  |---|---|
  | full layer from the roughness base | 4.01 |
  | no-slip wall 0.0107 delta below the melt-down plane | 4.01 |
  | no-slip wall at the melt-down plane | 3.61 |
  | slip length 0.0070 delta at the melt-down plane (`slip_len`) | 3.81 |

* **Smooth patches (`pfa_hs`, `pfa_as`).** With the wall lowered everywhere, a smooth patch at the melt-down
  plane is a thin block of linear damping between the wall and the plane, applied where the weight w is
  below one; the top edge is spread over one grid interval. No integral term and no three-dimensional
  storage, so slab mode (`nyb`, `nzb`) works. Homogeneous smooth wall built this way against a body-fitted
  channel: bulk velocity -0.12 % at Re_tau = 180 (block 1.9 wall units, 129 points), -0.07 % at
  Re_tau = 500 (5.4 wall units, 193 points, minimal channel); `pfa_as` = 3927 u_tau/delta.
  For comparison, blaq's mask (`rough_mode = 0`) as a full-height block from the roughness base gives
  -1.7 % (with integral term) and -2.2 % (without) on the same grid, the signed-distance forcing -0.8 %.
* **Other Reynolds numbers** (k/delta fixed): B unchanged, A multiplied by 180/Re_tau (assumption, no
  resolved reference). Minimal channels give dU+ = 7.83 (Re_tau = 500) and 9.59 (1000), a fully rough
  slope with k_s = 0.172 delta.
* **Gains are dimensional.** `pfa_as` and the gains of `&rough_nml` are inverse times in code units. Values
  quoted for blaq's scaling (laminar centreline velocity) are multiplied by U_cl,lam/u_tau (23 at
  Re_tau = 180) in runs scaled with u_tau, the integral gain by its square.
* Not validated: the edge between a rough and a smooth patch (the weight jumps from 1 to 0).

## Slip-length walls (`slip_len`)

`slip_len = l > 0` in `&flow` replaces the no-slip condition at both walls by u = l du/dn, w = l dw/dn,
v = 0 (n into the fluid). It is implicit: for every Fourier mode the wall values of the wall-normal
vorticity and of dv/dy are tied to their normal derivatives in the influence-matrix step, the mean flow
is treated in `mean_step`. Only for `ibc = 0` with a fixed pressure gradient; the general (slower) loop of
`linear_step` is used. Checks: laminar flow with l = 0.05 against the exact solution (error 2e-7),
turbulent field with l = 0.02 (residual of the condition 4e-6, v at the walls 1e-17).

## Time-mean three-dimensional velocity (`mean3d`)

With `mean3d = .true.` the Chebyshev coefficients of u, v, w are accumulated at every sample of the
statistics and written as a SIMSON `.u` file (`mean_file`) whenever `stat.dat` is written; the time in
its header is the start of the averaging. It works with slab mode (`nyb`, `nzb`; with `nzb < nz` the sum is taken slab by slab inside the linear
step, same result to round-off) and is not continued across restarts. Measured for 512 x 321 x 1024 with the
parametric forcing, single-precision build: 21 GB of GPU memory with `nyb = 81, nzb = 128`, against 47-59 GB
with all of z in one slab.

## Conjugate heat transfer with two temperature fields (`cht`)

Needs `rough = .true.`, `rough_mode = 2` (signed distance function) and `nsc >= 2*ncht`. One run
can carry `ncht` independent fluid/solid pairs on the same velocity field and geometry, each with
its own Prandtl number, conductivity ratio and heat capacity ratio. Pair m consists of

* scalar 2m-1: fluid temperature T_f (advection, `source_u(2m-1)`, `source_c(2m-1)`, Prandtl
  number `pr(2m-1)`),
* scalar 2m: solid temperature T_s (conduction and `cht_qs(m)` only; its diffusivity follows from
  `pr(2m-1)`, `cht_k(m)`, `cht_c(m)`; the values of `pr(2m)` and `source_u(2m)` are ignored).

Both fields are solved in the whole domain; T_f is physical where phi > 0, T_s where phi <= 0, so
in an output file take scalar 2m-1 in the fluid and scalar 2m in the solid (the statistics do
this by themselves, see `stat_mask`). Scalars above `2*ncht` are ordinary passive scalars (zero
at the immersed surface). Example with three pairs and one ordinary scalar:

    &scalar
      nsc = 7, ncht = 3
      pr       = 0.71, 0.71,  0.71, 0.71,  2.0, 2.0,  1.0    ! entries 2, 4, 6 are placeholders
      source_u = 1.0,  0.0,   1.0,  0.0,   1.0, 0.0,  1.0
      cht_k = 0.5, 10.0, 2.0
      cht_c = 0.5,  1.0, 0.5
      cht_delta = -5.0                                       ! coupling layer: 5 cells along the normal
    /

The description below is for one pair, K = k_s/k_f = `cht_k`, C = (rho c)_s/(rho c)_f = `cht_c`.

**Coupling at the surface** phi = 0 (T_f = T_s and k_f dT_f/dn = k_s dT_s/dn): each field is
continued into the other material and forced to a target in a layer of thickness `cht_delta`
behind the surface (full gain up to half the thickness, fading to zero at the edge).

* The field of the **less conducting** material takes the surface temperature: its target is the
  odd reflection about the surface value of the other field, 2 T_other(foot) - T_own(mirror point).
* The field of the **better conducting** material takes the heat flux: its target is
  T_own(foot) + (k_other/k_own) (T_other(x) - T_other(foot)), i.e. its own surface value and the
  gradient of the other field times the conductivity ratio, without extrapolation (`cht_neu = 1`;
  `cht_neu = 0` is the first version, a cubic through own values with a one-sided gradient).
  With this assignment the flux ratio is at most 1, which keeps the explicit coupling stable for
  any K (the opposite assignment diverged for K = 0.1).
* Forcing: proportional (`cht_gain`) plus a leaky integral part (`cht_gain_i`, leak time
  `rgh_tau`) on the solid field (reduced by min(1, K/C)) and on the fluid field where it takes the
  temperature. Without a leak (`rgh_tau = 0`) there is no integral part: the pair of fields drifts.
* **Continuation sources** (`cht_xsrc`, default on). Outside its own material a field is only a
  continuation, but it must be a smooth one, or it has a kink where the layer forcing ends. The
  temperature-side field gets there the source of the other field times the heat capacity ratio.
  The flux-side field o is continued as T_w + (k_t/k_o)(T_t - T_w), T_t the temperature-side
  field; this obeys the equation of field o if its source is
  S = (k_t/k_o) (N_t + (alpha_t - alpha_o) lap T_t), N_t = advection and sources of field t.
  The Laplacian is taken spectrally (one more backward FFT per pair). With N_t alone the
  continuation is right in the steady state but has the wrong time scale (cylinder: temperature
  fluctuations +50% for C = 0.1), with the time scale alone the steady heat balance of a wavy wall
  is off by 5% at K = 100.
* **Walls of the box** (`tbc = -1`, automatic): a field whose channel wall lies in the other
  material has no meaning there. It gets zero flux at that wall, except the solid field where it
  takes the heat flux (K >= 1) and the wall lies in the fluid: its wall gradient is 1/K times that
  of the fluid field.
* **Truncated solid** (`tbc = 4` for the solid field, `slab_l`, `slab_t`; source of 3 December 2026,
  binaries `simson_gpu_slab`, `simson_gpu_slab_sp`). A thick solid need not be inside the box: it is
  simulated up to the walls y = 0, 2 and continues behind them as a slab of thickness `slab_l` with
  the temperature `slab_t` at its outer surface. The slab is represented by its steady conduction
  solution for every Fourier mode: at the wall dT/dn = c (T - T_outer) with c = k coth(k `slab_l`) for
  the wavenumber k = sqrt(alfa^2 + beta^2) and c = 1/`slab_l` for the mean, where the mean also takes
  `slab_t` and the heat source of the solid (`cht_qs`) in the slab. The condition is part of the
  implicit step (homogeneous solutions as for the zero-flux walls). It is exact for the time mean,
  whatever the lateral variation of the temperature at the wall of the box; temperature
  fluctuations that reach that wall see a slab without heat capacity. The slab below the box is
  not stored: for mode k it is T(y) = T(0) sinh(k (y + L))/sinh(k L), for the mean the linear (with a
  source parabolic) profile. Without the heat capacity of the deep solid the thermal transient is
  short, which is the point for precursor runs. Status: the algebra agrees with a
  conduction solve on the full domain to 1e-9 (`../runs/sdf_tests/slab_bc_check.py`). Flat slab
  with exact solution, mean mode only (`flat_cht2.py 0 slab hw=0.1 slab=0.4 exe=simson_gpu_slab`,
  4 December 2026): wall temperature K = 1: -0.74 % with 65, -0.23 % with 129 points (`tfac=3`; the
  default run length leaves 1 % of transient in this wide gap), K = 10: -0.8, -0.3 %, K = 100:
  -0.7, -0.5 %, the same level as with the whole solid inside the box. Wavy wall with the solid cut at y = 0.15 (troughs at 0.25; `wavy_slab.py 0 a 64 97`, steady,
  64 x 97, deep solid from the analytic slab solution) against OpenFOAM, in brackets the run with
  the whole solid: interface temperature K = 1: -0.26 % (-0.33 %), K = 10: -0.41 % (-0.73 %),
  K = 100: -0.54 % (-1.06 %); rms difference of the solid field 0.5 to 0.9e-3 (0.6 to 1.2e-3) of the
  largest temperature. The truncated run is slightly better because the same points cover less
  height. Turbulent flow over the Thakkar roughness, three pairs in one run (`../runs/thakkar/setup_cht.py`,
  `compare_cht.py`, `cht_mon.py`; 256 x 193 x 128, 10 delta/u_tau of statistics, 0.111 delta of solid in
  the box, 0.389 delta as slab) against the Nek5000 cases fk15_lambda1/10/100 (`nek_cht.py`), temperatures
  in wall units, Nek5000 divided by its wall heat flux: centreline -1.4, -0.6, +0.3 % for K = 1, 10, 100;
  fluid-side difference T_c - T_f(mean plane) -2.4, -0.9, -0.1 %; peak rms fluctuation +3.2, -2.3, +0.4 %;
  heat leaving through the slab / heat generated 0.995 to 1.02 from the first turnover on. The
  K = 1 reference window is only 6.5 time units. Open: for K = 1 the fluctuation about the plane
  mean inside the roughness layer is 2.6 instead of 1.75. Cost: 0.30 s per step on an A5000 (six
  temperature fields).
  *How much of the solid to simulate* is free: the roughness can be moved away from the wall of the
  box and `slab_l` shortened by the same amount (Thakkar case: `setup.py ... ym=0.2`). More solid
  inside the box lets the temperature fluctuations decay before they reach the condition, but the
  Chebyshev grid is finest at the wall of the box, so the roughness moves into a coarser part of
  it, and the fluid gap shrinks (delta = 1 - ym; x, z box and wall unit scale with it). Thakkar
  roughness, 257 points:

  | mean plane at y = | solid below deepest valley (wall units) | grid levels in it | dy+ at mean plane | points for the dy+ of 0.1 |
  |---|---|---|---|---|
  | 0.10 | 5.7 | 20 | 1.07 | 257 |
  | 0.15 | 17.5 | 34 | 1.37 | 329 |
  | 0.20 | 30.7 | 44 | 1.66 | 397 |
  | 0.30 | 62.8 | 59 | 2.25 | 540 |

The velocity forcing is unchanged. The pairs do not interact.

**Verification** (`../runs/sdf_tests/`, binary of 2 December 2026; all with `rgh_smooth = 4`,
`rgh_delta = cht_delta = -5`, `rgh_tau = 10`, gains 100):

*Laminar flow over a wavy wall with heated fluid* (`wavy_cht.py`, `wc_diag.py`; references:
OpenFOAM chtMultiRegion and CaNS level-set IBM, 128 cells per wavelength, which differ from each
other by 0.1 to 0.5%). Six pairs in one run, transient from rest: largest deviation of the mean
fluid-core temperature (lower solid mean in brackets) from OpenFOAM over the whole history, in
per cent of the largest value:

| (K, C) | 64 x 97 | 128 x 129 |
|---|---|---|
| (1, 1)   | 0.23 (0.61) | 0.36 (0.54) |
| (10, 1)  | 0.05 (0.85) | 0.10 (0.70) |
| (100, 1) | 0.13 (0.72) | 0.11 (0.86) |
| (0.1, 1) | 0.47 (0.76) | 0.57 (0.92) |
| (1, 0.1) | 0.22 (0.71) | **diverged** |
| (1, 10)  | 1.0 (0.58)  | 0.80 (0.14) |

Steady interface temperature against OpenFOAM: K = 1: -0.27% (64 x 97), -0.16% (128 x 129);
K = 10: -0.73%, -0.47%; K = 100: -1.06%, -0.98%; K = 0.1 with C = 0.1 (separate run): +0.04% on
128 x 129. Heat leaving through the cooled walls / heat input for the pairs that
have reached the steady state: 0.996 to 1.007.

*Unsteady flow past a heated cylinder in a channel* (`cyl_cht.py`; OpenFOAM with 64 cells per
diameter, here 16 collocation cells per diameter, 192 x 129): mean fluid temperature +0.8 to
+1.0%, mean cylinder temperature +0.6 to +1.1%, rms of the cylinder temperature +3.5 to +7.3% for
the six pairs above (CaNS with the same resolution: 0.5 to 3.2%). The flow itself: bulk velocity
-1.4%, drag +3.6 to +3.9%, Strouhal number +1.0%.

*Flat slabs* (exact solutions): uniformly heated fluid (`flat_cht2.py`): surface temperature
-2.0 to -2.2% with 65 points for K = 0.1 to 10 (-1.2 to -1.6% for K = 100), -0.65 to -0.84% with 129
points (K = 100: -2.1% in the fluid field, -0.1% in the solid field; K = 0.5: +0.6%). Heat source u
(`old_tests_v26/flat_cht.py`): -0.09 to -0.13% with 65 points, +0.12 to +0.16% with 129 points
for K = 1 and 10; K = 0.1: +0.2% with 65 and +0.06% with 129 points.

**Limits found**

* The pair (K, C) = (1, 0.1) diverged on the 128 x 129 wavy wall with the time step 0.02 that was
  fine on 64 x 97. The Laplacian term of the continuation source has the factor |1/K - 1/C| (here
  9) and is explicit, so a solid that diffuses much faster than the fluid limits the time step on
  fine grids: with time steps 0.01 and 0.005 the same pair is stable on that grid. The code does not
  check this limit; watch such pairs.
* Coarse grids give a surface temperature that is about 2% low for flat walls with 65 points
  (uniform heating); it converges with the grid.
* A highly conducting isolated body (K = 100 cylinder) lags by up to 8% in the first part of the
  start-up, because its continuation in the fluid lacks the term (1 - 1/K) dT_w/dt.
* The cylinder (a bluff body in the channel centre, where the Chebyshev grid is coarsest) is not
  the target application: its bulk velocity varies between -3.9% and +1.5% with the resolution
  and the gains of the velocity forcing.
* Solid parts and fluid gaps should be thicker than the coupling layer.
* Not tested: conjugate heat transfer in turbulent flow.

Cost: see *Performance*.

## Tools

* `tools/cmp_u.py a.u b.u` — difference between two `.u` files, field by field.
* `tools/compare_lm.py stat.dat LM_mean.dat LM_fluc.dat out.png` — comparison with the
  Lee & Moser (2015) channel database (numbers); `tools/plot_lm.py` (same arguments plus a grid
  label) draws the validation figure.
* `tools/sdftools.py` — Python helpers: write signed-distance files and laminar start fields,
  read `.u` files and evaluate them spectrally at arbitrary points.
* `test/test_interp3.f90` — checks the 3-D interpolation of `rough_mode = 2` on the GPU against
  the host (they must agree exactly).
