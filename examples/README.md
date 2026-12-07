# Examples

Apart from `channel_180/`, these are the scripts and input files used during development, copied unchanged
apart from the paths. They document how the cases were set up and evaluated; they are not a self-contained
test suite: most of them read run directories and reference data of the development tree (`../pfa_busse180/...`,
`ref.npz`, a developed smooth-channel start field given by the environment variable `CHAN_SRC_FIELD`).

* `channel_180/` — classical smooth turbulent channel at Re_tau = 180, compared with Lee & Moser (2015).
  The only self-contained example: `setup.py` writes its own start field. Start here; see its `README.md`.
* `pfa_calibration/` — parametric forcing calibrated on the Jelly & Busse roughness at Re_tau = 180:
  `fit.py` (coefficients A(y), B(y) from the drag of a resolved reference), `fit0c.txt` (the resulting
  table: height above the roughness base, A, B in units of delta and u_tau), `trunc_eval.py` (comparison of
  the wall treatments), input files for the lowered wall (`chan_lowered_wall.nml`), the slip-length wall
  (`chan_slip.nml`) and the smooth wall as a penalised block (`chan_smooth_block.nml`).
* `minimal_channel/` — minimal-span channels (Yang, Stroh, Chung & Forooghi, J. Fluid Mech. 941 A47, 2022)
  at Re_tau = 500 and 1000, smooth and with the calibrated forcing; roughness function.
* `pfa_hetero/` — heterogeneous rough/smooth walls (streamwise stripes, spanwise stripes, checkerboard)
  without immersed boundary: `setup.py`, evaluation of the time-mean 3D field (`het_eval.py`, `het_du.py`,
  `het_profiles.py`, `het_plot.py`), an example input file.
