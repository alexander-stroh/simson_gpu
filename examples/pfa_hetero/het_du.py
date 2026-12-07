#!/usr/bin/python3
"""Roughness function of the heterogeneous cases: smooth-channel profile minus the time-mean profile, z+ = 40 ... 150 above the
melt-down plane, u_tau from the pressure gradient (global).  Plane average and averages over the rough / smooth patches."""
import os, sys, numpy as np
from scipy.interpolate import CubicSpline
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tools')); import sdftools as S
from het_eval import field
def stat(f, H, off):
    s = np.loadtxt(f); k = np.argsort(s[:, 0]); y = s[k, 0]*H - off; U = 0.5*(s[k, 1] + s[k, 1][::-1]); n = len(y)//2 + 1; return y[:n], U[:n]
ys, Us = stat('../pfa_busse180/smooth/stat.dat', 1.0, 0.0); zp = np.linspace(40, 150, 200); sm = CubicSpline(ys*180, Us)(zp)
def du(y, U): d = sm - CubicSpline(y*180, U)(zp); return d.mean(), d.min(), d.max()
c = np.load('../pfa_busse180/pfa_trunc2/case.npz'); print('homogeneous rough (pfa_trunc2): dU+ %.2f (%.2f ... %.2f)' % du(*stat('../pfa_busse180/pfa_trunc2/stat.dat', float(c['H']), float(c['off']))))
out = {}
for d in ('stream', 'span', 'checker'):
    hd, q, y, H, off, c = field(d); yy = S.ywall(q.shape[2])*H - off; o = np.argsort(yy); yy = yy[o]; U = q[0][:, o, :]; U = 0.5*(U + U[:, ::-1, :]); n = len(yy)//2 + 1
    nz, nx = U.shape[0], U.shape[2]; z = np.arange(nz)*8.0/nz; x = np.arange(nx)*8.0/nx
    rough = {'stream': (z < 4)[:, None] & np.ones(nx, bool)[None, :], 'span': np.ones(nz, bool)[:, None] & (x < 4)[None, :], 'checker': (x < 4)[None, :] != (z < 4)[:, None]}[d]
    Ut = U.transpose(0, 2, 1)                                                     # [z, x, y]
    a, r, s = du(yy[:n], Ut.mean(axis=(0, 1))[:n]), du(yy[:n], Ut[rough].mean(axis=0)[:n]), du(yy[:n], Ut[~rough].mean(axis=0)[:n])
    print(f'{d:8s}: dU+ plane average {a[0]:.2f} ({a[1]:.2f} ... {a[2]:.2f});  over the rough patches {r[0]:.2f} ({r[1]:.2f} ... {r[2]:.2f});  over the smooth patches {s[0]:.2f} ({s[1]:.2f} ... {s[2]:.2f})')
