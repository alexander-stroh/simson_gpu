#!/usr/bin/python3
"""Compare simson_gpu statistics (stat.dat) with the Lee & Moser (2015)
channel database (https://turbulence.oden.utexas.edu/channel2015/).

usage: compare_lm.py stat.dat LM_mean_prof.dat LM_vel_fluc_prof.dat [out.png] [label]
"""
import sys
import numpy as np

def load_stat(fn):
    hdr = {}
    with open(fn) as f:
        for line in f:
            if not line.startswith('#'):
                break
            if 'Re =' in line:
                t = line.replace('#', '').split()
                hdr['re'] = float(t[t.index('Re') + 2]); hdr['px'] = float(t[t.index('px') + 2])
            if 't =' in line:
                t = line.replace('#', '').split()
                hdr['t0'] = float(t[2]); hdr['t1'] = float(t[4]); hdr['n'] = int(t[6])
    return hdr, np.loadtxt(fn)

def main():
    stat, lm_mean, lm_fluc = sys.argv[1:4]
    out = sys.argv[4] if len(sys.argv) > 4 else 'compare_lm.png'
    label = sys.argv[5] if len(sys.argv) > 5 else 'simson_gpu'
    hdr, d = load_stat(stat)
    re = hdr['re']; utau = np.sqrt(-hdr['px']); retau = re * utau
    y = d[:, 0]; n = len(y); h = n // 2 + 1
    U, V, W, uu, vv, ww, uv = (d[:, k] for k in range(1, 8))
    # fluctuations, averaged over the two channel halves
    def sym(a, sign=1.0):
        return 0.5 * (a[:h] + sign * a[::-1][:h])
    yw = y[:h]
    Um = sym(U)
    uup = sym(uu - U * U); vvp = sym(vv - V * V); wwp = sym(ww - W * W)
    uvp = sym(uv - U * V, -1.0)
    yp = yw * retau
    m = np.loadtxt(lm_mean, comments='%'); f = np.loadtxt(lm_fluc, comments='%')
    lm_retau = m[-1, 1] / m[-1, 0]
    print(f'{label}: Re = {re:.1f}, u_tau = sqrt(-px) = {utau:.6f}, Re_tau = {retau:.3f} '
          f'(Lee & Moser: {lm_retau:.3f})')
    print(f'  averaging time {hdr["t1"] - hdr["t0"]:.1f} (= {(hdr["t1"] - hdr["t0"]) * utau:.1f} h/u_tau), '
          f'{hdr["n"]} samples')
    # wall shear from the mean profile (one-sided difference of the Chebyshev grid is
    # inaccurate; use the two points next to the wall only as a rough check)
    print(f'  bulk velocity U_b = {0.5 * np.trapz(U, y):.5f}  (U_b+ = {0.5 * np.trapz(U, y) / utau:.3f}), '
          f'centreline U_c+ = {Um[-1] / utau:.3f}  (LM: {m[-1, 2]:.3f})')
    # interpolate the reference onto our points for an error measure
    def err(ours, ref_y, ref, scale):
        r = np.interp(yp, ref_y, ref)
        return np.max(np.abs(ours - r)) / scale
    eU = err(Um / utau, m[:, 1], m[:, 2], m[-1, 2])
    print(f'  max |U+ - U+_LM| / U_c+          = {100 * eU:.2f} %')
    for name, ours, col in (("u'u'+", uup, 2), ("v'v'+", vvp, 3), ("w'w'+", wwp, 4), ("u'v'+", uvp, 5)):
        ref = np.interp(yp, f[:, 1], f[:, col])
        pk_o = ours[np.argmax(np.abs(ours))] / utau**2; pk_r = f[np.argmax(np.abs(f[:, col])), col]
        print(f"  {name}: peak {pk_o:8.4f} (LM {pk_r:8.4f}, {100 * (pk_o / pk_r - 1):+.1f} %),  "
              f"max abs diff over profile {np.max(np.abs(ours / utau**2 - ref)):.4f}")
    try:
        import matplotlib
        matplotlib.use('Agg')
        import matplotlib.pyplot as plt
    except Exception as e:  # pragma: no cover
        print('matplotlib not available, no plot written:', e); return
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
    ax[0].semilogx(m[1:, 1], m[1:, 2], 'k-', lw=1.5, label='Lee & Moser 2015')
    ax[0].semilogx(yp[1:], Um[1:] / utau, 'o', ms=3.5, mfc='none', color='C3', label=label)
    ax[0].set_xlabel('$y^+$'); ax[0].set_ylabel('$U^+$'); ax[0].legend(); ax[0].set_title('Mean velocity')
    for col, ours, c, nm in ((2, uup, 'C0', "$u'u'^+$"), (3, vvp, 'C2', "$v'v'^+$"), (4, wwp, 'C1', "$w'w'^+$")):
        ax[1].plot(f[:, 1], f[:, col], '-', color=c, lw=1.5)
        ax[1].plot(yp, ours / utau**2, 'o', ms=3.5, mfc='none', color=c, label=nm)
    ax[1].set_xlabel('$y^+$'); ax[1].set_title('Normal stresses (lines: Lee & Moser, symbols: ' + label + ')')
    ax[1].legend()
    ax[2].plot(f[:, 1], -f[:, 5], 'k-', lw=1.5, label="Lee & Moser 2015")
    ax[2].plot(yp, -uvp / utau**2, 'o', ms=3.5, mfc='none', color='C3', label=label)
    ax[2].set_xlabel('$y^+$'); ax[2].set_ylabel("$-u'v'^+$"); ax[2].legend(); ax[2].set_title('Reynolds shear stress')
    fig.tight_layout(); fig.savefig(out, dpi=130)
    print('  plot written to', out)

if __name__ == '__main__':
    main()
