"""Parametric forcing approach (PFA) for modelled roughness in simson_gpu (namelist &pfa_nml, file pfa.bin):
   F_x = -(A + B|u|) u, F_z = -(A + B|w|) w with A(d), B(d), d = height above the reference level y0(x,z).
write_pfa        writes the file
geometry         porosity eps(y), wetted area per volume s(y) and frontal area per volume s_f(y) of a height map
model_functions  A = k_K nu s^2/eps^3 (Kozeny-Carman), B = c_D s_f/2 (Forooghi et al. 2018, eqs 11, 12)"""
import struct
import numpy as np

def write_pfa(fn, d, A, B, y0, w):
    """d: uniform heights starting at 0; A, B on d (code units: 1/time, 1/length);
    y0, w: arrays [nzp, nxp] on the dealiased grid (reference level above the lower wall, weight 0...1)"""
    d = np.asarray(d, float); assert abs(d[0]) < 1e-14 and np.allclose(np.diff(d), d[1] - d[0])
    y0 = np.asarray(y0, float); w = np.asarray(w, float); nzp, nxp = y0.shape; assert w.shape == y0.shape
    with open(fn, 'wb') as f:
        f.write(struct.pack('<iiid', nxp, nzp, len(d), d[-1]))
        for a in (A, B, y0, w): f.write(np.ascontiguousarray(a, dtype='<f8').tobytes())

def geometry(h, lx, lz, y, flat=1e-6):
    """h[nz, nx]: periodic height map (above its base plane), lx, lz: its size, y: levels (uniform).
    Returns eps(y) (fluid fraction of the plane), s(y) (wetted surface per total volume) and s_f(y) (windward
    projected surface per total volume, flow along x); horizontal parts of the surface (|grad h| < flat) do not count."""
    nz, nx = h.shape; dx, dz = lx/nx, lz/nz
    hx = (np.roll(h, -1, 1) - np.roll(h, 1, 1))/(2*dx); hz = (np.roll(h, -1, 0) - np.roll(h, 1, 0))/(2*dz)
    g = np.sqrt(hx*hx + hz*hz); dy = y[1] - y[0]; edges = np.concatenate([y - dy/2, [y[-1] + dy/2]])
    ok = g > flat
    s = np.histogram(h[ok], edges, weights=np.sqrt(1 + g[ok]**2))[0]/(h.size*dy)
    up = ok & (hx > 0)
    sf = np.histogram(h[up], edges, weights=hx[up])[0]/(h.size*dy)
    eps = (h[None] < y[:, None, None]).mean((1, 2)) if h.size*len(y) < 4e8 else np.array([(h < v).mean() for v in y])
    return eps, s, sf

def model_functions(eps, s, sf, nu, kk=25.0, cd=1.5, amax=None):
    A = kk*nu*s**2/np.maximum(eps, 1e-12)**3; B = cd*sf/2
    if amax is not None: A = np.minimum(A, amax)
    return A, B
