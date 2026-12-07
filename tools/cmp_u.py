#!/usr/bin/python3
"""Compare two SIMSON .u files field by field.  usage: cmp_u.py a.u b.u"""
import sys, struct
import numpy as np

def read_u(fn):
    raw = np.fromfile(fn, dtype=np.uint8)
    l1 = struct.unpack('<i', raw[:4].tobytes())[0]
    nsc = (l1 - 44) // 16
    h = raw[4:4 + l1].tobytes()
    re, = struct.unpack('<d', h[:8]); xl, zl, t, xs = struct.unpack('<4d', h[12:44])
    o = l1 + 8
    nx, ny, nz, nfz = struct.unpack('<4i', raw[o + 4:o + 20].tobytes())
    o += 24 + 20
    rec = 8 * nx + 8
    nf = (raw.size - o) // (rec * ny * nz)
    d = raw[o:o + nf * nz * ny * rec].reshape(nf, nz, ny, rec)[..., 4:-4].copy().view('<f8')
    c = d[..., 0::2] + 1j * d[..., 1::2]          # (field, z, y, kx)
    return dict(re=re, xl=xl, zl=zl, t=t, nx=nx, ny=ny, nz=nz, nsc=nsc), c

ha, a = read_u(sys.argv[1]); hb, b = read_u(sys.argv[2])
print('A:', ha); print('B:', hb)
nz = ha['nz']
keep = [z for z in range(nz) if z != nz // 2]     # skip the unused oddball mode
names = ['u', 'v', 'w'] + ['theta%d' % i for i in range(1, 65)]
for i in range(min(a.shape[0], b.shape[0])):
    x = a[i][keep]; y = b[i][keep]
    dmax = np.abs(x - y).max(); ref = np.abs(y).max()
    # exclude the mean mode to see the size of the fluctuations
    y0 = y.copy(); y0[0, :, 0] = 0
    print(f'{names[i]:7s} max|A-B| = {dmax:.3e}   max|B| = {ref:.3e}   max|B fluct. modes| = {np.abs(y0).max():.3e}'
          f'   rel = {dmax / ref:.3e}')
