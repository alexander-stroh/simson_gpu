# Turbulent channel flow at Re_tau = 180

The classical smooth-wall case (Kim, Moin & Moser 1987), set up to match case "0180" of Lee & Moser (2015):
Re_tau = 182.088, box 4 pi x 2 x 2 pi, 192 x 129 x 192 points (dx+ = 11.9, dz+ = 6.0), constant pressure
gradient. The example needs nothing but the code: `setup.py` writes the start field itself.

    source ../../env.sh && make -C ../.. PREC=sp       # build ../../simson_gpu_sp
    python3 setup.py                                   # writes init.u and chan.nml (numpy needed)
    ../../simson_gpu_sp chan.nml > log.txt

Units are the channel half-height and the friction velocity (pressure gradient -1, Reynolds number in the
file header = Re_tau), so `stat.dat` and `history.dat` are in u_tau and delta/u_tau directly. `chan.nml` in
this directory is the file `setup.py` writes with its default options.

The start field is a turbulent-like mean profile plus streamwise vortices, oblique waves and noise. The flow
is turbulent after about 4 delta/u_tau; the wall shear overshoots to Re_tau = 200 and has settled by
t = 30, where the statistics start. They are averaged over the following 30 delta/u_tau (`spin=`, `avg=`).
The run takes 54 800 time steps: 45 minutes on one RTX A5000 with the `PREC=sp` build (0.049 s per step),
about 3.5 times longer in full double precision. Options of `setup.py` (`key=value`): `ret`, `lx`, `lz`,
`nx`, `ny`, `nz`, `spin`, `avg`, `gpu`, `amp`, `seed`.

## Comparison with Lee & Moser (2015)

The reference profiles `LM_Channel_0180_mean_prof.dat` and `LM_Channel_0180_vel_fluc_prof.dat` are not part
of this repository; they are available at https://turbulence.oden.utexas.edu/channel2015/.

    python3 ../../tools/compare_lm.py stat.dat LM_Channel_0180_mean_prof.dat LM_Channel_0180_vel_fluc_prof.dat
    python3 ../../tools/plot_lm.py stat.dat LM_Channel_0180_mean_prof.dat LM_Channel_0180_vel_fluc_prof.dat validation.png "192 x 129 x 192"

Result of this set-up (30 delta/u_tau of averaging, `PREC=sp` build):

| | simson_gpu | Lee & Moser | difference |
|---|---|---|---|
| U_b+ | 15.735 | | |
| U_c+ | 18.316 | 18.268 | +0.3 % |
| peak u'u'+ | 7.095 | 7.137 | -0.6 % |
| peak v'v'+ | 0.715 | 0.720 | -0.7 % |
| peak w'w'+ | 1.191 | 1.205 | -1.2 % |
| peak -u'v'+ | 0.725 | 0.728 | -0.4 % |

The largest difference of the mean profile is 0.29 % of U_c+. With 30 delta/u_tau the mean profile is
converged to a few tenths of a percent only; a longer average (`avg=`) and a finer grid in x reduce the
remaining differences.

![validation](validation.png)
