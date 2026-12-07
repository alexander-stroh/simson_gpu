#!/usr/bin/python3
"""Heterogeneous rough/smooth channels: calibrated PFA (Jelly & Busse roughness) on half of each wall, smooth wall at
the mean roughness height (melt-down plane) on the other half.  No immersed boundary:

  setup.py [nx=128 ny=129 nz=256 spin=20 avg=60 ret=180 out=.]  -> <out>/stream/ span/ checker/   (nothing is started)

Reference units as in ../pfa_busse180: delta = melt-down plane ... centre, u_tau^2 = -dp/dx delta, nu = 1/ret.
Box 8 x 2 x 8 delta between the melt-down planes.  The no-slip walls lie OFF = 0.0107 delta below the melt-down plane, at
the top of the closed part of the roughness layer (../pfa_busse180/pfa_trunc2: same dU+ as the full layer):
half-height H = 1 + OFF, code units length H, velocity u_tau, Re = ret H, retau = Re sqrt(H).
Both walls carry the same pattern (mirror image), patch size 4 delta:
  stream   streamwise stripes: rough 0 <= z < 4, smooth 4 <= z < 8 (heterogeneous in the spanwise direction)
  span     spanwise stripes:   rough 0 <= x < 4, smooth 4 <= x < 8
  checker  checkerboard of four 4 x 4 patches, rough where (x < 4) != (z < 4)
Rough patches: PFA above the wall, coefficients ../pfa_busse180/fit0c.txt (cut at the highest crest), v damped with |u| (factor 2).
Smooth patches: penalised block from the wall to the melt-down plane (pfa_hs, pfa_as; ../pfa_busse180/blk_smooth: U_b -0.1 %)."""
import sys, os, struct
import numpy as np
from scipy.fft import dct
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tools')); import sdftools as S, pfatools as P
o = dict(nx=128, ny=129, nz=256, spin=20.0, avg=60.0, ret=180, out='.')
for a in sys.argv[1:]:
    k, v = a.split('='); o[k] = type(o[k])(v)
os.makedirs(o['out'], exist_ok=True)
nx, ny, nz = o['nx'], o['ny'], o['nz']; nxp, nzp = 3*nx//2, 3*nz//2
SRC = os.environ.get('CHAN_SRC_FIELD', 'r180_192b/end.u')   # developed smooth-channel field (blaq scaling) used as start field; USRC = 4200.0/182.088
cs = np.load('../pfa_busse180/pfa_fit0vm2/case.npz'); KAVG, KMAX = float(cs['kavg']), float(cs['kmax'])
OFF = float(np.load('../pfa_busse180/pfa_trunc2/case.npz')['off']); H = 1.0 + OFF
RET, L, PATCH = float(o['ret']), 8.0, 4.0
ABIG = 10000/180.0/KAVG**2
with open('../pfa_busse180/pfa_trunc2/pfa.bin', 'rb') as f:                                     # table of the validated shifted-wall case (from fit0c.txt), code units
    _, _, nt, dm = struct.unpack('<iiid', f.read(20)); A = np.fromfile(f, '<f8', nt)/H; B = np.fromfile(f, '<f8', nt)/H; d = np.linspace(0.0, dm*H, nt)
assert A.max() < 0.999*ABIG                                                                     # closed part is below the wall
A = A*180.0/RET                                                                                 # other Re_tau: viscous part ~ nu, B unchanged (as ../busse_minimal)

def init(fn, re, xl, zl, scale):
    hd, cc = S.read_u(SRC); nzo, nyo, nko = cc.shape[1:]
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
        q[:kz, :, :kx] = cc[i, :kz, :, :kx]; q[nz - kz + 1:, :, :kx] = cc[i, nzo - kz + 1:, :, :kx]
        out[i] = res(q.transpose(1, 0, 2)).transpose(1, 0, 2)*scale
    with open(fn, 'wb') as f:
        b = struct.pack('<d', re) + struct.pack('<i', 0) + struct.pack('<4d', xl, zl, 0.0, 0.0)
        f.write(struct.pack('<i', len(b)) + b + struct.pack('<i', len(b)))
        f.write(struct.pack('<6i', 16, nx, ny, nz, 0, 16)); f.write(struct.pack('<i', 12) + struct.pack('<i', 1) + struct.pack('<d', 1.0) + struct.pack('<i', 12))
        r = np.zeros((nz, ny), dtype=[('a', '<i4'), ('d', '<f8', nx), ('b', '<i4')]); r['a'] = 8*nx; r['b'] = 8*nx
        for i in range(3):
            r['d'] = out[i].view('<f8').reshape(nz, ny, nx); f.write(r.tobytes())

x = np.arange(nxp)*L/nxp; z = np.arange(nzp)*L/nzp; X, Z = np.meshgrid(x, z, indexing='ij')      # reference units
def edge(q): return np.minimum(q % PATCH, PATCH - q % PATCH)                                     # distance to the nearest patch boundary
PAT = {'stream': (Z < PATCH, edge(Z)), 'span': (X < PATCH, edge(X)), 'checker': ((X < PATCH) != (Z < PATCH), np.minimum(edge(X), edge(Z)))}
yw = S.ywall(ny)*H                                                                               # height above the lower base, reference units
re = RET*H; tun = 1.0/H
for name, (rough, de) in PAT.items():
    name = o['out'] + '/' + name; os.makedirs(name, exist_ok=True)
    P.write_pfa(name + '/pfa.bin', d/H, A*H, B*H, np.zeros((nzp, nxp)), rough.T.astype(float))
    init(name + '/init.u', re, L/H, L/H, USRC)
    np.savez(name + '/case.npz', H=H, off=OFF, kavg=KAVG, kmax=KMAX, retau=RET, L=L, patch=PATCH, rough=rough)
    open(name + '/chan.nml', 'w').write(f"""! {name}: PFA roughness (Jelly & Busse, calibrated, wall {OFF:.4f} delta below the melt-down plane) / smooth wall at the melt-down plane (penalised block), patches of {PATCH} delta, Re_tau = {RET:.0f}; box {L} x 2 x {L} delta
! code units: length H = {H:.6f} delta, velocity u_tau, time H/u_tau
&run
  init_file = 'init.u', end_file = 'end.u'
  tmax = {(o['spin'] + o['avg'])*tun:.4f}, dt = 0.0, nst = 4, cflmaxin = 0.8, ilog = 1000, tsave_int = {10*tun:.4f}, gpu_id = 0
/
&flow
  cflux = .false., retau = {re*np.sqrt(H):.6f}
/
&scalar
  nsc = 0
/
&stats
  ixys = 10, txys = {o['spin']*tun:.4f}, mean3d = .true.
/
&pfa_nml
  pfa = .true., pfa_file = 'pfa.bin', pfa_upper = .true., pfa_v = .true., pfa_vmag = .true., pfa_fv = 2.0, pfa_hs = {OFF/H:.6f}, pfa_as = {ABIG*H:.2f}
/
""")
    print(f'{name:8s}: rough fraction {rough.mean():.3f}')
jb = int((yw[ny//2:] < OFF).sum())
print(f'grid {nx} x {ny} x {nz}: dx+ {L*RET/nx:.2f}, dz+ {L*RET/nz:.2f} (dealiased {L*RET/nxp:.2f}, {L*RET/nzp:.2f}); wall {OFF*RET:.2f} wall units below the melt-down plane, '
      f'{jb} grid points inside the smooth block; forcing up to {d[np.nonzero(A + B)[0].max()]*RET:.1f} wall units above the wall; max A {A.max()*H:.0f}, block {ABIG*H:.0f} (code units)')
