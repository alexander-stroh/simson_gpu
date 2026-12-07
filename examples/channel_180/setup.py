#!/usr/bin/env python3
"""Classical turbulent channel flow at Re_tau = 180 (Kim, Moin & Moser 1987; Lee & Moser 2015), self-contained:
writes the start field init.u and the input file chan.nml into the current directory.

  setup.py [ret=182.088 lx=12.566371 lz=6.283185 nx=192 ny=129 nz=192 spin=30 avg=30 gpu=0 amp=1 seed=1]

Units: channel half-height delta, friction velocity u_tau (pressure gradient -1), time delta/u_tau; the Reynolds
number in the file header is Re_tau.  spin = time before the statistics start, avg = averaging time.
The start field is a turbulent-like mean profile (Reichardt) plus streamwise vortices, oblique waves and noise
with wall-normal velocities of about 2 u_tau; it becomes turbulent within a few delta/u_tau.  amp scales the
disturbance.  Default Re_tau is the one of the Lee & Moser (2015) case "0180"."""
import sys, struct
import numpy as np

o = dict(ret=182.088, lx=4*np.pi, lz=2*np.pi, nx=192, ny=129, nz=192, spin=30.0, avg=30.0, gpu=0, amp=1.0, seed=1)
for a in sys.argv[1:]:
    k, v = a.split('='); o[k] = type(o[k])(float(v))
ret, lx, lz, nx, ny, nz = o['ret'], o['lx'], o['lz'], o['nx'], o['ny'], o['nz']

eta = np.cos(np.pi*np.arange(ny)/(ny - 1))                 # index 0 = upper wall
yp = (1 - np.abs(eta))*ret                                 # wall distance in wall units
U = np.log(1 + 0.41*yp)/0.41 + 7.8*(1 - np.exp(-yp/11) - yp/11*np.exp(-yp/3))      # Reichardt

x = np.arange(nx)*lx/nx; z = np.arange(nz)*lz/nz
Z, Y, X = np.meshgrid(z, eta, x, indexing='ij')            # arrays [z, y, x]
g = (1 - Y**2)**2; gy = -4*Y*(1 - Y**2)                    # g and dg/dy: zero with zero slope at the walls
al, be = 2*np.pi/lx, 2*np.pi/lz
rng = np.random.default_rng(o['seed']); A = o['amp']
u = np.zeros_like(X); v = np.zeros_like(X); w = np.zeros_like(X)
# streamwise vortices: stream function psi(y, z), v = dpsi/dz, w = -dpsi/dy
for m, a in ((2, 0.5), (3, 0.3)):
    ph = rng.uniform(0, 2*np.pi)
    v += A*a*g*np.cos(m*be*Z + ph); w += -A*a*gy*np.sin(m*be*Z + ph)/(m*be)
# oblique waves: for each pair (kx, kz) a solenoidal field u = dpsi/dy, v = -dpsi/dx with psi = g sin(kx x) cos(kz z)
for kx, kz, a in ((1, 1, 0.6), (1, 2, 0.6), (2, 1, 0.4), (2, 3, 0.4), (3, 2, 0.3), (4, 4, 0.2)):
    px_, pz_ = rng.uniform(0, 2*np.pi, 2)
    c = A*a*np.cos(kz*be*Z + pz_)/(kx*al)
    u += c*gy*np.sin(kx*al*X + px_); v += -c*g*kx*al*np.cos(kx*al*X + px_)
# broadband noise (the solver keeps the wall-normal velocity and vorticity, i.e. the solenoidal part)
for q in (u, v, w): q += A*0.2*g*rng.standard_normal(q.shape)
u += U[None, :, None]

def coef(q):                                               # Fourier coefficients [z, y, kx], kx = 0 .. nx/2-1
    c = np.fft.fft(np.fft.rfft(q, axis=2), axis=0)/(nx*nz)
    c[nz//2] = 0                                           # unused "oddball" mode
    return c[:, :, :nx//2]

with open('init.u', 'wb') as f:
    h = struct.pack('<d', ret) + struct.pack('<i', 0) + struct.pack('<4d', lx, lz, 0.0, 0.0)
    f.write(struct.pack('<i', len(h)) + h + struct.pack('<i', len(h)))
    f.write(struct.pack('<6i', 16, nx, ny, nz, 0, 16))
    f.write(struct.pack('<i', 12) + struct.pack('<i', 1) + struct.pack('<d', 1.0) + struct.pack('<i', 12))
    rec = np.dtype([('a', '<i4'), ('d', '<f8', nx), ('b', '<i4')])
    for q in (u, v, w):
        c = coef(q); r = np.empty((nz, ny), rec); r['a'] = r['b'] = 8*nx
        r['d'][..., 0::2] = c.real; r['d'][..., 1::2] = c.imag
        r.tofile(f)

tmax = o['spin'] + o['avg']
open('chan.nml', 'w').write(f"""! turbulent channel Re_tau = {ret:g}, box {lx:.4f} x 2 x {lz:.4f}, {nx} x {ny} x {nz}
! velocity unit u_tau, time unit delta/u_tau; statistics from t = {o['spin']:g}
&run
  init_file = 'init.u', end_file = 'end.u'
  tmax = {tmax:.4f}, dt = 0.0, nst = 4, cflmaxin = 0.8, ilog = 1000, gpu_id = {o['gpu']}
/
&flow
  cflux = .false., retau = {ret:.6f}
/
&scalar
  nsc = 0
/
&stats
  ixys = 10, txys = {o['spin']:.4f}
/
""")
print(f'init.u, chan.nml written: Re_tau = {ret:g}, {nx} x {ny} x {nz}, dx+ = {lx*ret/nx:.1f}, dz+ = {lz*ret/nz:.1f}, '
      f'bulk velocity of the start field {0.5*np.trapz(U[::-1], eta[::-1]):.2f} u_tau, max |v| {np.abs(v).max():.2f} u_tau')
