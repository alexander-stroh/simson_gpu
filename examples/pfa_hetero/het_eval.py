#!/usr/bin/python3
"""Heterogeneous cases: plane-averaged and local time-mean flow from stat.dat and mean.u.   het_eval.py [stream span checker]"""
import os, sys, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tools')); import sdftools as S
def field(d):
    c = np.load(d + '/case.npz'); H, off = float(c['H']), float(c['off'])
    hd, cc = S.read_u(d + '/mean.u'); nz, ny, nk = cc.shape[1:]; nx = 2*nk
    full = np.zeros((3, nz, ny, nk + 1), complex); full[..., :nk] = cc[:3]
    q = np.fft.irfft(np.fft.ifft(full, axis=1)*nz, n=nx, axis=3)*nx                # [comp, z, y, x]
    y = (1 - np.cos(np.pi*np.arange(ny)/(ny - 1)))*H - off                          # height above the lower melt-down plane
    if y[0] > y[-1]: pass
    return hd, q, y, H, off, c
if __name__ == '__main__':
    s0 = np.loadtxt('../pfa_busse180/smooth/stat.dat'); n0 = len(s0)//2 + 1; print(f'homogeneous smooth U_b+ {np.trapz(s0[:n0, 1], s0[:n0, 0]):.3f}; homogeneous rough (pfa_trunc2) see ../pfa_busse180')
    for d in sys.argv[1:] or ['stream', 'span', 'checker']:
        try: hd, q, y, H, off, c = field(d)
        except Exception as e: print(d, 'not available', e); continue
        st = np.loadtxt(d + '/stat.dat'); k = np.argsort(st[:, 0]); ys = st[k, 0]*H - off; Us = st[k, 1]
        yy = S.ywall(len(y))*H - off; o = np.argsort(yy); yy = yy[o]; q = q[:, :, o, :]
        Um = q[0].mean(axis=(0, 2)); print(f'{d}: mean.u t = {hd["t"]:.2f}; max |U_plane(mean.u) - U(stat.dat)| = {np.abs(Um - np.interp(yy, ys, Us)).max():.2e}')
        m = (yy >= 0) & (yy <= 2.0); ub = np.trapz(Um[m], yy[m])/2.0
        nz, nx = q.shape[1], q.shape[3]; z = np.arange(nz)*8.0/nz; x = np.arange(nx)*8.0/nx
        rough = {'stream': (z < 4)[:, None] & np.ones(nx, bool)[None, :], 'span': np.ones(nz, bool)[:, None] & (x < 4)[None, :], 'checker': (x < 4)[None, :] != (z < 4)[:, None]}[d]
        Ul = np.trapz(q[0][:, m, :], yy[m], axis=1)/2.0                              # local bulk velocity [z, x]
        print(f'   U_b+ between the melt-down planes {ub:.3f}; over the rough patches {Ul[rough].mean():.3f}, over the smooth patches {Ul[~rough].mean():.3f}')
        print(f'   max |V| {np.abs(q[1]).max():.3f}, max |W| {np.abs(q[2]).max():.3f} (time mean, u_tau); centreline U min/max {q[0][:, len(yy)//2, :].min():.2f} / {q[0][:, len(yy)//2, :].max():.2f}')
