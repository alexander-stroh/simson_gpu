#!/usr/bin/python3
"""Time-mean flow of the heterogeneous cases (lower half of the channel) -> het_mean.png"""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
import sys; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tools')); import sdftools as S
from het_eval import field
KM = 0.22544 - 0.118942                                             # highest crest above the melt-down plane
fig, ax = plt.subplots(3, 1, figsize=(11, 9.5), constrained_layout=True)
def prep(d):
    if 'Final time' not in open(d + '/log.txt').read(): raise RuntimeError('not finished')
    hd, q, y, H, off, c = field(d); yy = S.ywall(q.shape[2])*H - off; o = np.argsort(yy); q = q[:, :, o, :]
    q = 0.5*(q + q[:, :, ::-1, :]*np.array([1.0, -1.0, 1.0])[:, None, None, None]); return q, yy[o]             # both walls carry the same pattern
def deco(a, xl, title, edges):
    a.set_ylim(-0.0107, 1.0); a.set_xlim(0, 8); a.set_ylabel(r'$y/\delta$ above the melt-down plane'); a.set_xlabel(xl); a.set_title(title, loc='left', fontsize=10)
    for e0, e1 in edges: a.fill_between([e0, e1], -0.0107, KM, color='0.25', alpha=0.35, lw=0); a.text(0.5*(e0 + e1), 0.03, 'rough (PFA)', ha='center', fontsize=8, color='k')
try:
    q, y = prep('stream'); nz = q.shape[1]; z = np.arange(nz)*8.0/nz; U, V, W = q.mean(axis=3)                      # [z, y]
    m = y <= 1.0; cf = ax[0].contourf(z, y[m], U[:, m].T, levels=np.linspace(0, 19, 20), cmap='Blues'); fig.colorbar(cf, ax=ax[0], label=r'$\overline{U}^+$')
    yi = np.linspace(0.02, 0.98, 17); zi = z[::6]; Vi = np.array([np.interp(yi, y, V[k]) for k in range(0, nz, 6)]); Wi = np.array([np.interp(yi, y, W[k]) for k in range(0, nz, 6)])
    Q = ax[0].quiver(zi, yi, Wi.T, Vi.T, scale=9, width=0.0016, color='k'); ax[0].quiverkey(Q, 0.93, 1.05, 0.2, r'$0.2\,u_\tau$', labelpos='E', fontproperties={'size': 8})
    deco(ax[0], r'$z/\delta$', f'stream (streamwise stripes): U averaged in x and time, arrows (W, V); max |W| = {np.abs(W).max():.2f}, max |V| = {np.abs(V).max():.2f} $u_\\tau$', [(0, 4)])
except Exception as e: ax[0].set_title(f'stream: {e}')
try:
    q, y = prep('span'); nx = q.shape[3]; x = np.arange(nx)*8.0/nx; U, V, W = q.mean(axis=1)                        # [y, x]
    m = y <= 1.0; cf = ax[1].contourf(x, y[m], U[m], levels=np.linspace(0, 19, 20), cmap='Blues'); fig.colorbar(cf, ax=ax[1], label=r'$\overline{U}^+$')
    ax[1].contour(x, y[m], V[m], levels=[-0.2, -0.1, -0.05, 0.05, 0.1, 0.2], colors='k', linewidths=0.7)
    deco(ax[1], r'$x/\delta$ (flow from left to right)', f'span (spanwise stripes): spanwise- and time-averaged U; lines: V = ±0.05, ±0.1, ±0.2 $u_\\tau$ (dashed negative); max |V| = {np.abs(V).max():.2f} $u_\\tau$', [(0, 4)])
except Exception as e: ax[1].set_title(f'span: {e}')
try:
    q, y = prep('checker'); nz, nx = q.shape[1], q.shape[3]; z = np.arange(nz)*8.0/nz; x = np.arange(nx)*8.0/nx; m = (y >= 0) & (y <= 2.0)
    Ul = np.trapz(q[0][:, m, :], y[m], axis=1)/2.0; cf = ax[2].contourf(x, z, Ul, levels=14, cmap='Blues'); fig.colorbar(cf, ax=ax[2], label=r'local bulk velocity $U_b^+(x,z)$')
    ax[2].contour(x, z, ((x < 4)[None, :] != (z < 4)[:, None]).astype(float), levels=[0.5], colors='k', linewidths=1.0)
    for xx, zz, t in ((2, 6, 'rough'), (6, 2, 'rough'), (2, 2, 'smooth'), (6, 6, 'smooth')): ax[2].text(xx, zz, t, ha='center', fontsize=9)
    ax[2].set_xlabel(r'$x/\delta$ (flow from left to right)'); ax[2].set_ylabel(r'$z/\delta$'); ax[2].set_title('checker: time-mean velocity averaged over the channel height (top view)', loc='left', fontsize=10)
except Exception as e: ax[2].set_title(f'checker: not finished'); ax[2].axis('off')
fig.suptitle(r'Heterogeneous rough/smooth channels, Re$_\tau$ = 180, 8$\delta$ x 2$\delta$ x 8$\delta$, 128 x 129 x 256, averaged over 60 $\delta/u_\tau$', fontsize=11)
fig.savefig('het_mean.png', dpi=130); print('het_mean.png')
