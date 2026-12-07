#!/usr/bin/python3
"""Minimal channels (Yang, Stroh, Chung & Forooghi, JFM 941 A47, 2022) for the Jelly & Busse roughness modelled by the
calibrated parametric forcing, and the smooth reference in the same box, at Re_tau = 500 and 1000.

  setup.py            -> smooth_500/ pfa_500/ smooth_1000/ pfa_1000/   (nothing is started)

Box (both Re): Lx x Lz = 2.4 x 0.8 delta (the paper's M1; Lz >= k_max/0.4 = 0.56 delta, Lz+ >= 100, Lx >= max(1000+, 3 Lz)).
The forcing is homogeneous in x and z, so there is no roughness-wavelength criterion.
Reference units as in ../pfa_busse180: delta = melt-down plane ... centre, u_tau^2 = -dp/dx delta, nu = 1/Re_tau;
rough case: no-slip walls at the roughness base, half-height H = 1 + k_avg; code units length H, velocity u_tau.
Roughness kept in outer units (k_avg = 0.119 delta, k_max = 0.225 delta), so k+ grows with Re_tau.
Coefficients: ../pfa_busse180/fit0c.txt (fitted at Re_tau = 180 to the IBM run), v damped with |u|, factor 2. Scaling to
the new Re_tau (an ASSUMPTION, not validated: there is no resolved reference at 500 / 1000):
   B (form drag)        unchanged in outer units
   A (viscous drag)     x 180/Re_tau  (A ~ nu), where the layer is open
   A in the closed part (U_ref < 0.03 at 180; acts as a no-penetration bound) unchanged in outer units
Grid: dx+ = 12.5, dz+ = 6.25 (before dealiasing), Chebyshev in y."""
import sys, os, struct
import numpy as np
from scipy.fft import dct
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tools')); import sdftools as S, pfatools as P
SRC = os.environ.get('CHAN_SRC_FIELD', 'r180_192b/end.u')   # developed smooth-channel field (blaq scaling) used as start field; USRC = 4200.0/182.088
FIT = '../pfa_busse180/fit0c.txt'; cs = np.load('../pfa_busse180/pfa_fit0vm2/case.npz'); H, KAVG, KMAX = float(cs['H']), float(cs['kavg']), float(cs['kmax'])
LX, LZ, FV, SPIN, TAVG = 2.4, 0.8, 2.0, 15.0, 55.0
CASES = {500: (96, 193, 64), 1000: (192, 321, 128)}
ABIG = 10000/180.0/KAVG**2

def init(fn, re, xl, zl, scale, nx, ny, nz):
    hd, c = S.read_u(SRC); nzo, nyo, nko = c.shape[1:]
    out = np.zeros((3, nz, ny, nx//2), dtype=complex); kx = min(nko, nx//2); kz = min(nzo//2, nz//2)
    def res(f):
        n = f.shape[0]
        def r(q):
            X = dct(q, type=1, axis=0)/(n - 1); X[0] *= 0.5; X[-1] *= 0.5
            b = np.zeros((ny,) + q.shape[1:]); k = min(n, ny); b[:k] = X[:k]; b[1:-1] *= 0.5
            return dct(b, type=1, axis=0)
        return r(f.real) + 1j*r(f.imag)
    for i in range(3):
        q = np.zeros((nz, nyo, nx//2), dtype=complex)
        q[:kz, :, :kx] = c[i, :kz, :, :kx]; q[nz - kz + 1:, :, :kx] = c[i, nzo - kz + 1:, :, :kx]
        out[i] = res(q.transpose(1, 0, 2)).transpose(1, 0, 2)*scale
    with open(fn, 'wb') as f:
        b = struct.pack('<d', re) + struct.pack('<i', 0) + struct.pack('<4d', xl, zl, 0.0, 0.0)
        f.write(struct.pack('<i', len(b)) + b + struct.pack('<i', len(b)))
        f.write(struct.pack('<6i', 16, nx, ny, nz, 0, 16)); f.write(struct.pack('<i', 12) + struct.pack('<i', 1) + struct.pack('<d', 1.0) + struct.pack('<i', 12))
        r = np.zeros((nz, ny), dtype=[('a', '<i4'), ('d', '<f8', nx), ('b', '<i4')]); r['a'] = 8*nx; r['b'] = 8*nx
        for i in range(3):
            r['d'] = out[i].view('<f8').reshape(nz, ny, nx); f.write(r.tobytes())
def nml(dd, retau, tun, extra, note):
    open(f'{dd}/chan.nml', 'w').write(f"""! {note}
&run
  init_file = 'init.u', end_file = 'end.u'
  tmax = {(SPIN + TAVG)*tun:.4f}, dt = 0.0, nst = 4, cflmaxin = 0.8, ilog = 1000, gpu_id = 0
  tsave_int = {10*tun:.4f}
/
&flow
  cflux = .false., retau = {retau:.6f}
/
&scalar
  nsc = 0
/
&stats
  ixys = 10, txys = {SPIN*tun:.4f}
/
{extra}""")
c = np.loadtxt(FIT); d, A0, B = c[:, 0], c[:, 1], c[:, 2]
for ret, (nx, ny, nz) in CASES.items():
    ds = f'smooth_{ret}'; os.makedirs(ds, exist_ok=True)
    init(ds + '/init.u', float(ret), LX, LZ, USRC, nx, ny, nz)
    nml(ds, ret, 1.0, '', f'smooth minimal channel Re_tau = {ret}, box {LX} x 2 x {LZ}, {nx} x {ny} x {nz}; units delta, u_tau')
    dp = f'pfa_{ret}'; os.makedirs(dp, exist_ok=True)
    A = np.where(A0 >= 0.999*ABIG, A0, A0*180.0/ret)
    re = ret*H; init(dp + '/init.u', re, LX/H, LZ/H, USRC, nx, ny, nz)
    nxp, nzp = 3*nx//2, 3*nz//2
    P.write_pfa(dp + '/pfa.bin', d/H, A*H, B*H, np.zeros((nzp, nxp)), np.ones((nzp, nxp)))
    np.savetxt(dp + '/coeff.txt', np.c_[d, d/KAVG, A, B], fmt='%.6e', header=f'Re_tau = {ret}: d (above the base)  d/k_avg  A  B  (reference units)')
    nml(dp, re*np.sqrt(H), 1.0/H, f"&pfa_nml\n  pfa = .true., pfa_file = 'pfa.bin', pfa_upper = .true., pfa_v = .true., pfa_vmag = .true., pfa_fv = {FV}\n/\n",
        f'PFA minimal channel, Jelly & Busse roughness, Re_tau = {ret} (delta from the melt-down plane); half-height H = {H:.6f} delta = 1, units H, u_tau; box {LX} x {LZ} delta; coefficients fit0 of Re_tau = 180 rescaled')
    np.savez(dp + '/case.npz', H=H, kavg=KAVG, kmax=KMAX, retau=ret)
    th = np.pi*np.arange(ny)/(ny - 1); y = 1 - np.cos(th); dy = np.gradient(y)
    jm, jc = np.argmin(abs(y*H - KAVG)), np.argmin(abs(y*H - KMAX))
    print(f'Re_tau {ret}: {nx} x {ny} x {nz}  dx+ {LX*ret/nx:.1f} dz+ {LZ*ret/nz:.2f}  Lx+ {LX*ret:.0f} Lz+ {LZ*ret:.0f} y_c+ {0.4*LZ*ret:.0f}  k_avg+ {KAVG*ret:.0f} k_max+ {KMAX*ret:.0f}'
          f'  PFA: dy+ wall {dy[1]*H*ret:.2f}, melt-down {dy[jm]*H*ret:.1f}, crest {dy[jc]*H*ret:.1f}, centre {dy[ny//2]*H*ret:.1f}; points below crest {jc}; dt limit {2/(FV*A.max()*H)*H:.2e} delta/u_tau')
