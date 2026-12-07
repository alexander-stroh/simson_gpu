#!/usr/bin/python3
"""Helpers for simson_gpu immersed-boundary tests: signed distance files,
SIMSON .u files (write a laminar start field, read and evaluate a field)."""
import struct
import numpy as np

def ywall(ny):
    """wall distance of the collocation points, index 0 = upper wall (y = 2)"""
    return 1.0 + np.cos(np.pi*np.arange(ny)/(ny - 1))

def write_sdf(fn, phi):
    """phi[ix, iz, iy] on x_i = i*xl/nxp, z_k = k*zl/nzp, y_j = ywall(ny)[j]; > 0 fluid"""
    nxp, nzp, ny = phi.shape
    with open(fn, 'wb') as f:
        f.write(struct.pack('<iii', nxp, nzp, ny))
        f.write(np.ascontiguousarray(phi.transpose(2, 1, 0)).astype('<f8').tobytes())

def sdf_flat(nxp, nzp, ny, hlow, hupp):
    y = ywall(ny)
    phi1 = np.minimum(y - hlow, (2.0 - hupp) - y)
    return np.broadcast_to(phi1[None, None, :], (nxp, nzp, ny)).copy()

def dist_curve(x, y, f, fp, fpp, lx, nsamp=8192):
    """signed distance of points (x, y) to the periodic curve y = f(x) (> 0 above); exact (Newton)"""
    s0 = np.linspace(0, lx, nsamp, endpoint=False)
    out = np.empty_like(x)
    for i0 in range(0, len(x), 2048):
        xx, yy = x[i0:i0 + 2048], y[i0:i0 + 2048]
        ds = (s0[None, :] - xx[:, None] + lx/2) % lx - lx/2
        d2 = ds**2 + (f(s0)[None, :] - yy[:, None])**2
        s = xx + ds[np.arange(len(xx)), np.argmin(d2, axis=1)]
        for _ in range(30):
            g = (s - xx) + (f(s) - yy)*fp(s)
            dg = 1 + fp(s)**2 + (f(s) - yy)*fpp(s)
            s -= g/np.where(np.abs(dg) > 1e-12, dg, 1e-12)
        out[i0:i0 + 2048] = np.sign(yy - f(xx))*np.sqrt((s - xx)**2 + (f(s) - yy)**2)
    return out

def sdf_wavy(nxp, nzp, ny, xl, h0, amp):
    """lower surface y = h0 + amp*sin(2 pi x/xl), upper surface 2 - (same): mirror-symmetric channel"""
    k = 2*np.pi/xl
    f = lambda s: h0 + amp*np.sin(k*s); fp = lambda s: amp*k*np.cos(k*s); fpp = lambda s: -amp*k*k*np.sin(k*s)
    x = np.arange(nxp)*xl/nxp; y = ywall(ny)
    X, Y = np.meshgrid(x, y, indexing='ij')
    phi2 = np.minimum(dist_curve(X.ravel(), Y.ravel(), f, fp, fpp, xl),
                      dist_curve(X.ravel(), 2.0 - Y.ravel(), f, fp, fpp, xl)).reshape(nxp, ny)
    return np.broadcast_to(phi2[:, None, :], (nxp, nzp, ny)).copy()

def write_u_laminar(fn, re, xl, zl, nx, ny, nz, prof):
    """start field: mean streamwise velocity prof(y_wall) (array of ny values, index 0 = upper wall)"""
    with open(fn, 'wb') as f:
        h = struct.pack('<d', re) + struct.pack('<i', 0) + struct.pack('<4d', xl, zl, 0.0, 0.0)
        f.write(struct.pack('<i', len(h)) + h + struct.pack('<i', len(h)))
        f.write(struct.pack('<6i', 16, nx, ny, nz, 0, 16))
        f.write(struct.pack('<i', 12) + struct.pack('<i', 1) + struct.pack('<d', 1.0) + struct.pack('<i', 12))
        zero = struct.pack('<i', 8*nx) + np.zeros(nx).tobytes() + struct.pack('<i', 8*nx)
        for i in range(3):
            for z in range(nz):
                for y in range(ny):
                    if i == 0 and z == 0:
                        row = np.zeros(nx); row[0] = prof[y]
                        f.write(struct.pack('<i', 8*nx) + row.astype('<f8').tobytes() + struct.pack('<i', 8*nx))
                    else:
                        f.write(zero)

def read_u(fn):
    """returns header dict and complex coefficients c[field, z, y, kx]"""
    raw = np.fromfile(fn, dtype=np.uint8)
    l1 = struct.unpack('<i', raw[:4].tobytes())[0]
    h = raw[4:4 + l1].tobytes()
    re, = struct.unpack('<d', h[:8]); xl, zl, t, xs = struct.unpack('<4d', h[12:44])
    o = l1 + 8
    nx, ny, nz, _ = struct.unpack('<4i', raw[o + 4:o + 20].tobytes())
    o += 24 + 20
    rec = 8*nx + 8
    nf = (raw.size - o)//(rec*ny*nz)
    d = raw[o:o + nf*nz*ny*rec].reshape(nf, nz, ny, rec)[..., 4:-4].copy().view('<f8')
    return dict(re=re, xl=xl, zl=zl, t=t, nx=nx, ny=ny, nz=nz), d[..., 0::2] + 1j*d[..., 1::2]

def eval_xy(c2, xl, x, y):
    """evaluate a z-averaged field given by c2[y_index, kx] (kz = 0 plane) at points (x, y):
    exact Fourier sum in x, barycentric Chebyshev interpolation in y (y = wall distance in [0, 2])"""
    ny, nkx = c2.shape
    k = np.arange(nkx); fac = np.where(k == 0, 1.0, 2.0)
    yw = ywall(ny)
    w = np.ones(ny); w[1::2] = -1; w[0] *= 0.5; w[-1] *= 0.5        # barycentric weights (Chebyshev-Lobatto)
    out = np.empty(len(x))
    for i0 in range(0, len(x), 4096):
        xx, yy = x[i0:i0 + 4096], y[i0:i0 + 4096]
        e = np.exp(1j*2*np.pi/xl*np.outer(xx, k))*fac               # (npts, nkx)
        dy = yy[:, None] - yw[None, :]
        hit = np.abs(dy) < 1e-14
        dy[hit] = 1.0
        b = w[None, :]/dy
        b[hit.any(axis=1)] = 0.0
        b[hit] = 1.0
        b /= b.sum(axis=1, keepdims=True)                           # (npts, ny)
        out[i0:i0 + 4096] = np.real(np.einsum('pj,jk,pk->p', b, c2, e))
    return out
