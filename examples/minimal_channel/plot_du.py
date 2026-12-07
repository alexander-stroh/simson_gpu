#!/usr/bin/python3
"""Roughness function of the calibrated PFA (Jelly & Busse surface): offset profiles and dU+ against k_s+.  -> roughness_function.png
k_s is taken from the highest available Re_tau assuming it is fully rough: dU+ = ln(k_s+)/0.4 + 5.2 - 8.48."""
import os
from scipy.interpolate import CubicSpline
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
def stat(d):
    s = np.loadtxt(d + '/stat.dat'); k = np.argsort(s[:, 0]); y, U = s[k, 0], s[k, 1]; U = 0.5*(U + U[::-1]); n = len(y)//2 + 1; return y[:n], U[:n]
B180 = '../pfa_busse180/'; c = np.load(B180 + 'pfa_fit0vm2/case.npz'); H, ka, km = float(c['H']), float(c['kavg']), float(c['kmax'])
cases = [(180, B180 + 'smooth', B180 + 'pfa_fit0vm2', 40.0, 150.0, 'full span 6 x 3 $\\delta$')]
for r in (500, 1000):
    if os.path.exists(f'pfa_{r}/stat.dat') and os.path.exists(f'smooth_{r}/stat.dat') and 'Final' in open(f'pfa_{r}/log.txt').read() and 'Final' in open(f'smooth_{r}/log.txt').read():
        cases.append((r, f'smooth_{r}', f'pfa_{r}', (km - ka)*r, 0.32*r, 'minimal 2.4 x 0.8 $\\delta$'))
COL = {180: '#2a78d6', 500: '#eb6834', 1000: '#1baf7a'}; INK = '#0b0b0b'; G = '#8a8985'
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False})
fig, (a, b) = plt.subplots(1, 2, figsize=(12.5, 4.8), constrained_layout=True); res = []
for r, ds, dp, z0, z1, box in cases:
    ys, Us = stat(ds); yr, Ur = stat(dp); zp = np.logspace(0.3, np.log10(0.95*r), 300); du = CubicSpline(ys*r, Us)(zp) - CubicSpline((yr*H - ka)*r, Ur)(zp)   # linear interpolation between the two grids leaves kinks
    w = (zp >= z0) & (zp <= z1); m = du[w].mean(); res.append((r, m))
    a.semilogx(zp, du, color=COL[r], lw=1.2, alpha=0.45); a.semilogx(zp[w], du[w], color=COL[r], lw=2.6, label=f'Re$_\\tau$ = {r} ({box}): $\\Delta U^+$ = {m:.2f}')
    print(f'Re_tau {r}: dU+ = {m:.2f}  window z+ {z0:.0f}..{z1:.0f}')
a.set_xlim(2, 1000); a.set_ylim(0, 10); a.set_xlabel('$z^+$ from the melt-down plane'); a.set_ylabel('$U^+_{smooth} - U^+_{rough}$')
a.legend(frameon=False, loc='lower right', fontsize=9); a.set_title('Velocity offset (thick: averaging window)', loc='left', fontsize=11)
rmax, dmax = res[-1]; ksd = np.exp(0.4*(dmax - 5.2 + 8.48))/rmax
ks = np.logspace(0, 2.6, 200)
b.semilogx(ks, np.log(ks)/0.4 + 5.2 - 8.48, color=G, lw=1.2, ls='--', label='fully rough asymptote'); b.semilogx(ks, np.log(1 + 0.3*ks)/0.4, color=G, lw=1.2, ls=':', label='Colebrook')
for r, m in res:
    b.plot(ksd*r, m, 'o', ms=9, color=COL[r], mec='white', mew=2, zorder=3); b.annotate(f'PFA, Re$_\\tau$ = {r}', (ksd*r, m), xytext=(9, -11), textcoords='offset points', fontsize=9, color=INK)
b.plot(ksd*180, 3.99, 'x', ms=9, mew=2, color=INK, zorder=4, label='IBM (CaNS fine), Re$_\\tau$ = 180')
b.set_xlim(3, 400); b.set_ylim(0, 11); b.set_xlabel(f'$k_s^+$   with $k_s$ = {ksd:.3f} $\\delta$ = {ksd/ka:.2f} $k_{{avg}}$ = {ksd/km:.2f} $k_{{max}}$'); b.set_ylabel('$\\Delta U^+$')
b.legend(frameon=False, loc='upper left', fontsize=9); b.set_title(f'Roughness function ($k_s$ fixed by the Re$_\\tau$ = {rmax} point)', loc='left', fontsize=11)
fig.suptitle('Jelly & Busse roughness as calibrated PFA (simson_gpu): $k/\\delta$ fixed, $k_{avg}^+$ = ' + ', '.join(f'{ka*r:.0f}' for r, _ in res), fontsize=11)
fig.savefig('roughness_function.png', dpi=120); print(f'k_s/delta = {ksd:.4f}; roughness_function.png')
