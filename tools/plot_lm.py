#!/usr/bin/python3
"""Validation figure: simson_gpu statistics (stat.dat) against Lee & Moser (2015), Re_tau = 180.

usage: plot_lm.py stat.dat LM_mean_prof.dat LM_vel_fluc_prof.dat out.png "grid label"
"""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from compare_lm import load_stat
try:
    from scipy.interpolate import CubicSpline
    interp = lambda x, xr, fr: CubicSpline(xr, fr)(x)
except Exception:
    interp = np.interp

INK, INK2, GRID = '#191919', '#666666', '#e6e6e6'
C = {'uu': '#257de0', 'vv': '#f47230', 'ww': '#00b894', 'uv': '#f2a600'}   # categorical slots 1-4, fixed order
NAME = {'uu': r"$\overline{u'u'}^+$", 'vv': r"$\overline{v'v'}^+$", 'ww': r"$\overline{w'w'}^+$", 'uv': r"$-\overline{u'v'}^+$"}

def main():
    stat, lm_mean, lm_fluc, out = sys.argv[1:5]
    grid = sys.argv[5] if len(sys.argv) > 5 else ''
    hdr, d = load_stat(stat)
    utau = np.sqrt(-hdr['px']); retau = hdr['re']*utau
    y = d[:, 0]; h = len(y)//2 + 1
    U, V, W, uu, vv, ww, uv = (d[:, k] for k in range(1, 8))
    sym = lambda a, s=1.0: 0.5*(a[:h] + s*a[::-1][:h])            # average of the two channel halves
    yp = y[:h]*retau
    Up = sym(U)/utau
    q = {'uu': sym(uu - U*U)/utau**2, 'vv': sym(vv - V*V)/utau**2, 'ww': sym(ww - W*W)/utau**2,
         'uv': -sym(uv - U*V, -1.0)/utau**2}
    m = np.loadtxt(lm_mean, comments='%'); f = np.loadtxt(lm_fluc, comments='%')
    ref = {'uu': f[:, 2], 'vv': f[:, 3], 'ww': f[:, 4], 'uv': -f[:, 5]}
    T = (hdr['t1'] - hdr['t0'])*utau

    plt.rcParams.update({'font.size': 10.5, 'axes.edgecolor': INK2, 'axes.labelcolor': INK, 'text.color': INK,
                         'xtick.color': INK2, 'ytick.color': INK2, 'axes.spines.top': False, 'axes.spines.right': False,
                         'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.8, 'axes.axisbelow': True,
                         'mathtext.fontset': 'dejavusans'})
    fig, ax = plt.subplots(2, 2, figsize=(12.5, 8.6))
    mk = dict(marker='o', ls='none', ms=5.2, mew=1.3, mfc='white')
    ref_kw = dict(color=INK, lw=1.6)

    # (a) mean velocity
    a = ax[0, 0]
    a.semilogx(m[1:, 1], m[1:, 2], **ref_kw, label='Lee & Moser (2015)')
    a.semilogx(yp[1:], Up[1:], mec=C['uu'], **mk, label=f'simson_gpu {grid}')
    a.set_xlabel('$y^+$'); a.set_ylabel('$U^+$'); a.set_xlim(0.04, 220)
    a.set_title('Mean velocity', loc='left', fontweight='bold')
    a.legend(frameon=False, loc='upper left')
    eU = np.max(np.abs(Up - np.interp(yp, m[:, 1], m[:, 2]))[yp <= m[-1, 1]])
    a.text(0.97, 0.06, f'max $|\\Delta U^+|$ = {eU:.3f}   ({100*eU/m[-1, 2]:.2f}% of $U_c^+$)', transform=a.transAxes,
           ha='right', color=INK2)

    # (b) normal stresses, direct labels
    a = ax[0, 1]
    a.plot([], [], **ref_kw, label='Lee & Moser (2015)')
    for k in ('uu', 'ww', 'vv'):
        a.plot(f[:, 1], ref[k], **ref_kw)
        a.plot(yp, q[k], mec=C[k], **mk, label=f'{NAME[k]}  simson_gpu')
    a.set_xlabel('$y^+$'); a.set_xlim(0, 185); a.set_ylim(0, 7.6)
    a.set_title('Normal stresses', loc='left', fontweight='bold')
    a.legend(frameon=False, loc='upper right')

    # (c) Reynolds shear stress
    a = ax[1, 0]
    a.plot(f[:, 1], ref['uv'], **ref_kw, label='Lee & Moser (2015)')
    a.plot(yp, q['uv'], mec=C['uv'], **mk, label=f'simson_gpu {grid}')
    a.set_xlabel('$y^+$'); a.set_ylabel(NAME['uv']); a.set_xlim(0, 185); a.set_ylim(0, 0.8)
    a.set_title('Reynolds shear stress', loc='left', fontweight='bold')
    a.legend(frameon=False, loc='upper right')

    # (d) deviation from the reference
    a = ax[1, 1]
    a.axhline(0, color=INK2, lw=1.0)
    ok = yp <= f[-1, 1]                                            # range covered by the reference
    for k in ('uu', 'ww', 'vv', 'uv'):
        dq = q[k][ok] - interp(yp[ok], f[:, 1], ref[k])
        a.plot(yp[ok], dq, color=C[k], lw=2.0, label=NAME[k])
        pk = ref[k].max()
        print(f'{k}: peak {q[k].max():.4f} (LM {pk:.4f}, {100*(q[k].max()/pk - 1):+.1f}%), max |diff| {np.abs(dq).max():.4f}')
    a.legend(frameon=False, loc='lower right', ncol=2)
    a.set_xlabel('$y^+$'); a.set_ylabel('simson_gpu $-$ Lee & Moser  (units of $u_\\tau^2$)'); a.set_xlim(0, 185)
    a.set_title('Deviation of the stresses from the reference', loc='left', fontweight='bold')

    fig.suptitle(f'Turbulent channel flow, $Re_\\tau$ = {retau:.1f}:  simson_gpu {grid}  vs  Lee & Moser (2015)\n'
                 f'box {15:g} $\\times$ 2 $\\times$ {8:g},  averaged over {hdr["t1"] - hdr["t0"]:.0f} time units '
                 f'= {T:.0f} $h/u_\\tau$,  both channel halves', fontsize=11.5, x=0.02, y=0.985, ha='left')
    fig.tight_layout(rect=(0, 0, 1, 0.985))
    fig.savefig(out, dpi=140, facecolor='white')
    print('written', out)

if __name__ == '__main__':
    main()
