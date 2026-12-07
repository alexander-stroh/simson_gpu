#!/usr/bin/python3
"""Roughness function of the minimal-channel pairs:  evaluate.py [500 1000]  -> table, dU_<Re>.png
dU+ = U+_smooth - U+_rough at equal z+ from the melt-down plane, averaged from the crests to the critical height
z_c+ = 0.4 Lz+ (Yang et al. 2022); also given against the log law U+ = ln(z+)/0.4 + 5.2."""
import sys
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
LZ = 0.8
def stat(d):
    s = np.loadtxt(d + '/stat.dat'); k = np.argsort(s[:, 0]); y, U = s[k, 0], s[k, 1]; U = 0.5*(U + U[::-1]); n = len(y)//2 + 1
    return y[:n], U[:n], open(d + '/stat.dat').readlines()[1].strip()
for ret in [int(a) for a in sys.argv[1:]] or [500]:
    c = np.load(f'pfa_{ret}/case.npz'); H, ka, km = float(c['H']), float(c['kavg']), float(c['kmax'])
    ys, Us, hs = stat(f'smooth_{ret}'); yr, Ur, hr = stat(f'pfa_{ret}'); dr = yr*H - ka
    zc = 0.4*LZ*ret; z0 = (km - ka)*ret; zp = np.linspace(z0, zc, 200)
    sm = np.interp(zp, ys*ret, Us); ro = np.interp(zp, dr*ret, Ur); du = sm - ro; dl = np.log(zp)/0.4 + 5.2 - ro
    ubs = np.trapz(Us, ys); ubr = np.trapz(Ur[dr >= 0], dr[dr >= 0])
    print(f'Re_tau {ret}:  smooth {hs}\n              rough  {hr}')
    print(f'  window z+ = {z0:.0f} ... {zc:.0f} (crest ... critical height)')
    print(f'  dU+ vs smooth minimal channel: {du.mean():.2f} (min {du.min():.2f}, max {du.max():.2f});  vs log law: {dl.mean():.2f} (at z_c: {dl[-1]:.2f})')
    print(f'  smooth vs log law in the window: {(sm - np.log(zp)/0.4 - 5.2).mean():+.2f};  U_b+ smooth {ubs:.2f}, rough (above the melt-down plane) {ubr:.2f}')
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False})
    fig, a = plt.subplots(figsize=(7, 4.6), constrained_layout=True)
    a.axvspan(z0, zc, color='#f1f0ec', lw=0, zorder=0)
    z = np.logspace(1, np.log10(ret), 50); a.semilogx(z, np.log(z)/0.4 + 5.2, color='#8a8985', lw=1, ls=':', label='log law')
    a.semilogx(ys[1:]*ret, Us[1:], color='#0b0b0b', lw=2, label='smooth')
    m = dr > 0; a.semilogx(dr[m]*ret, Ur[m], color='#2a78d6', lw=2, label=f'PFA rough: $\\Delta U^+$ = {du.mean():.2f}')
    a.set_xlim(1, ret); a.set_ylim(0, 28); a.set_xlabel('$z^+$ from the melt-down plane'); a.set_ylabel('$U^+$'); a.legend(frameon=False, loc='upper left')
    a.set_title(f'Minimal channel 2.4 x 0.8 $\\delta$, Re$_\\tau$ = {ret}; shaded: crest to critical height', loc='left', fontsize=10)
    fig.savefig(f'dU_{ret}.png', dpi=120)
