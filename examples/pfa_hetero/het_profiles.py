#!/usr/bin/python3
"""Mean velocity profiles of the heterogeneous cases against the homogeneous smooth and rough channels -> het_profiles.png"""
import os, sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../tools')); import sdftools as S
from het_eval import field
def stat(f, H, off):
    s = np.loadtxt(f); k = np.argsort(s[:, 0]); y = s[k, 0]*H - off; U = 0.5*(s[k, 1] + s[k, 1][::-1]); n = len(y)//2 + 1; return y[:n]*180, U[:n]
sm = stat('../pfa_busse180/smooth/stat.dat', 1.0, 0.0); c = np.load('../pfa_busse180/pfa_trunc2/case.npz'); ro = stat('../pfa_busse180/pfa_trunc2/stat.dat', float(c['H']), float(c['off']))
COL = {'stream': '#2a78d6', 'span': '#eb6834', 'checker': '#1baf7a'}; NAME = {'stream': 'streamwise stripes', 'span': 'spanwise stripes', 'checker': 'checkerboard'}
P = {}
for d in COL:
    hd, q, y, H, off, c = field(d); yy = S.ywall(q.shape[2])*H - off; o = np.argsort(yy); yy = yy[o]; U = q[0][:, o, :]; U = 0.5*(U + U[:, ::-1, :]); n = len(yy)//2 + 1
    nz, nx = U.shape[0], U.shape[2]; z = np.arange(nz)*8.0/nz; x = np.arange(nx)*8.0/nx
    rough = {'stream': (z < 4)[:, None] & np.ones(nx, bool)[None, :], 'span': np.ones(nz, bool)[:, None] & (x < 4)[None, :], 'checker': (x < 4)[None, :] != (z < 4)[:, None]}[d]
    Ut = U.transpose(0, 2, 1); P[d] = (yy[:n]*180, Ut.mean(axis=(0, 1))[:n], Ut[rough].mean(axis=0)[:n], Ut[~rough].mean(axis=0)[:n])
fig, ax = plt.subplots(2, 2, figsize=(12, 9), constrained_layout=True, sharex=True, sharey=True); ax = ax.ravel()
def refs(a):
    a.plot(*sm, color='0.25', lw=1.6, label='homogeneous smooth'); a.plot(*ro, color='0.25', lw=1.6, ls='--', label='homogeneous rough (PFA)')
    R = np.load('../pfa_busse180/ref.npz'); a.plot(R['fine_rough_d']*180, R['fine_rough_U'], color='0.25', lw=1.6, ls=':', label='homogeneous rough (resolved, IBM)')
    a.axvspan(40, 150, color='0.9', lw=0, zorder=0); a.set_xscale('log'); a.set_xlim(1, 180); a.set_ylim(0, 19); a.spines[['top', 'right']].set_visible(False)
refs(ax[0])
for d in COL: ax[0].plot(P[d][0], P[d][1], color=COL[d], lw=2, label=NAME[d])
ax[0].set_title('Plane average', loc='left', fontsize=10); ax[0].legend(frameon=False, fontsize=9, loc='upper left'); ax[0].text(77, 0.6, r'window for $\Delta U^+$', ha='center', fontsize=8, color='0.35')
for a, d in zip(ax[1:], COL):
    refs(a); a.plot(P[d][0], P[d][1], color=COL[d], lw=1.2, alpha=0.5, label='plane average'); a.plot(P[d][0], P[d][2], color=COL[d], lw=2, ls='--', label='over the rough patches'); a.plot(P[d][0], P[d][3], color=COL[d], lw=2, label='over the smooth patches')
    a.set_title(NAME[d].capitalize(), loc='left', fontsize=10); a.legend(frameon=False, fontsize=9, loc='upper left')
for a in ax[2:]: a.set_xlabel(r'$z^+$ above the melt-down plane')
for a in ax[::2]: a.set_ylabel(r'$\overline{U}^+$ (global $u_\tau$)')
fig.suptitle(r'Heterogeneous rough/smooth channels, Re$_\tau$ = 180: time-mean velocity profiles (both walls averaged, 60 $\delta/u_\tau$)', fontsize=11)
fig.savefig('het_profiles.png', dpi=130); print('het_profiles.png')
